using DelimitedFiles
using CairoMakie
using Statistics
using Printf
using FFTW

const DIR        = @__DIR__
const RED_FILE   = joinpath(DIR, "Chanel1 red .CSV")
const GREEN_FILE = joinpath(DIR, "Chanel2 green .CSV")
const LAMBDA_RED = 632.8e-9   # m
const DLAMBDA_RED = 0.001e-9  # m  (He-Ne spec uncertainty)

function load_signal(path::String)
    data = readdlm(path, ',', Float64)
    return data[:, 1], data[:, 2]
end

function bandpass_filter(V::Vector{Float64}, dt::Float64, f_low::Float64, f_high::Float64)
    Vf    = rfft(V)
    freqs = (0:length(Vf)-1) ./ (length(V) * dt)
    mask  = (freqs .>= f_low) .& (freqs .<= f_high)
    return irfft(Vf .* mask, length(V))
end

"""
    find_zero_crossings(t, V) -> Vector{Float64}

Return interpolated crossing times where V changes sign.
"""
function find_zero_crossings(t::Vector{Float64}, V::Vector{Float64})::Vector{Float64}
    crossings = Float64[]
    for i in 1:(length(V) - 1)
        if V[i] * V[i+1] < 0.0
            frac = -V[i] / (V[i+1] - V[i])
            push!(crossings, t[i] + frac * (t[i+1] - t[i]))
        end
    end
    return crossings
end

"""
    count_peaks(V; min_prominence) -> Vector{Int}

Return indices of positive peaks above min_prominence * max(|V|),
with a minimum-spacing filter to reject duplicate peaks from
quantization noise (relevant for the coarsely digitized green channel).
"""
function count_peaks(V::Vector{Float64}; min_prominence::Float64 = 0.15)
    amp    = maximum(abs.(V))
    thresh = min_prominence * amp
    raw    = Int[]
    for i in 2:length(V)-1
        if V[i] > V[i-1] && V[i] >= V[i+1] && V[i] > thresh
            push!(raw, i)
        end
    end
    length(raw) < 3 && return raw
    med_sp = median(diff(raw))
    kept   = [raw[1]]
    for i in 2:length(raw)
        if raw[i] - kept[end] > med_sp / 3
            push!(kept, raw[i])
        end
    end
    return kept
end

"""
    inst_frequency(crossings) -> (t_mid, f_inst)

Instantaneous frequency from half-periods between consecutive zero crossings.
"""
function inst_frequency(crossings::Vector{Float64})
    half_per = diff(crossings)
    t_mid    = (crossings[1:end-1] .+ crossings[2:end]) ./ 2
    f_inst   = 1.0 ./ (2.0 .* half_per)
    return t_mid, f_inst
end

"""
    wavelength_uncertainty(lambda_green, N_red, N_green) -> Delta_lambda (m)

Combines:
  a+b) integer fringe count + sampling boundary: ΔN = sqrt(2) per channel
  c)   reference wavelength: Δλ_red = 0.001 nm
"""
function wavelength_uncertainty(lambda_green::Float64,
                                 N_red::Float64, N_green::Float64)::Float64
    DN = sqrt(2.0)
    return lambda_green * sqrt(
        (DN / N_red)^2 + (DN / N_green)^2 + (DLAMBDA_RED / LAMBDA_RED)^2
    )
end

function main()
    t_red,   Vr_raw = load_signal(RED_FILE)
    t_green, Vg_raw = load_signal(GREEN_FILE)

    Vr = Vr_raw .- mean(Vr_raw)
    Vg = Vg_raw .- mean(Vg_raw)

    dt = t_red[2] - t_red[1]   # sample interval, ~10 ns

    # Bandpass 50–700 kHz: removes DC drift and quantization steps.
    # The green channel has 1 mV digitization on an ~8 mV swing, causing
    # ~3x false zero crossings on the raw signal.
    f_lo, f_hi = 50e3, 700e3
    Vr_f = bandpass_filter(Vr, dt, f_lo, f_hi)
    Vg_f = bandpass_filter(Vg, dt, f_lo, f_hi)

    # Zero crossings on filtered signal
    zc_red   = find_zero_crossings(t_red,   Vr_f)
    zc_green = find_zero_crossings(t_green, Vg_f)

    # Primary fringe count: peaks (robust against amplitude modulation + quant. noise)
    pk_red   = count_peaks(Vr_f; min_prominence = 0.15)
    pk_green = count_peaks(Vg_f; min_prominence = 0.15)
    N_red    = Float64(length(pk_red))
    N_green  = Float64(length(pk_green))

    # Zero-crossing fringe counts (for reference/comparison)
    N_red_zc   = length(zc_red)   / 2.0
    N_green_zc = length(zc_green) / 2.0

    lambda_green    = LAMBDA_RED * (N_red / N_green)
    lambda_green_nm = lambda_green * 1e9

    Dlambda_green    = wavelength_uncertainty(lambda_green, N_red, N_green)
    Dlambda_green_nm = Dlambda_green * 1e9

    t_mid_r, f_inst_r = inst_frequency(zc_red)
    t_mid_g, f_inst_g = inst_frequency(zc_green)

    med_fr = median(f_inst_r)
    med_fg = median(f_inst_g)
    mask_r = (f_inst_r .> 0) .& (f_inst_r .< 3 * med_fr)
    mask_g = (f_inst_g .> 0) .& (f_inst_g .< 3 * med_fg)

    # Mirror velocity from red channel zero crossings
    # Each half-period T½ = mirror moves λ_red/2  →  v = λ_red / (2·T½)
    half_periods_red = diff(zc_red)
    t_midpoints_vel  = zc_red[1:end-1] .+ half_periods_red ./ 2   # s
    v_mirror         = LAMBDA_RED ./ (2.0 .* half_periods_red)     # m/s

    # Mirror position: each half-period = exactly λ_red/2 of displacement
    position = cumsum(fill(LAMBDA_RED / 2.0, length(half_periods_red)))  # m

    # Filter velocity spikes for stats (same mask as freq)
    v_med  = median(v_mirror)
    v_mask = (v_mirror .> 0) .& (v_mirror .< 3 * v_med)
    v_clean = v_mirror[v_mask]

    cum_red   = (1:length(zc_red))   ./ 2.0
    cum_green = (1:length(zc_green)) ./ 2.0

    t_us_r = t_red   .* 1e6
    t_us_g = t_green .* 1e6

    # ── Figure 1: Signals ─────────────────────────────────────────────────────
    yr_amp = maximum(abs.(Vr_f)) * 1.4
    yg_amp = maximum(abs.(Vg_f)) * 1.4

    fig1 = Figure(size = (1200, 820), figure_padding = (10, 15, 10, 10))

    ax1a = Axis(fig1[2, 1];
                ylabel = "Voltage (mV)",
                xticklabelsvisible = false,
                title = "Red Channel — reference (λ = 632.8 nm)",
                limits = (t_us_r[1], t_us_r[end], -yr_amp * 1e3, yr_amp * 1e3),
                titlesize = 12, ylabelsize = 12, xticklabelsize = 11)
    ax1b = Axis(fig1[3, 1];
                xlabel = "Time (µs)",
                ylabel = "Voltage (mV)",
                title = "Green Channel — unknown wavelength",
                limits = (t_us_g[1], t_us_g[end], -yg_amp * 1e3, yg_amp * 1e3),
                titlesize = 12, ylabelsize = 12, xlabelsize = 12, xticklabelsize = 11)
    linkxaxes!(ax1a, ax1b)
    rowsize!(fig1.layout, 2, Relative(0.44))
    rowsize!(fig1.layout, 3, Relative(0.44))
    rowgap!(fig1.layout, 6)

    # Red panel: faded raw + bold filtered + zero-crossing dots on x-axis + peak triangles
    lines!(ax1a, t_us_r, Vr .* 1e3;
           color = (:firebrick, 0.20), linewidth = 0.8, label = "Raw")
    lines!(ax1a, t_us_r, Vr_f .* 1e3;
           color = :firebrick, linewidth = 1.6, label = "Filtered")
    scatter!(ax1a, zc_red .* 1e6, fill(-yr_amp * 1e3 * 0.85, length(zc_red));
             color = :darkred, markersize = 5, marker = :dtriangle,
             label = "Zero crossings ($(length(zc_red)))")
    scatter!(ax1a, t_red[pk_red] .* 1e6, Vr_f[pk_red] .* 1e3;
             color = :black, markersize = 9, marker = :utriangle,
             label = "Peaks (N = $(round(Int, N_red)))")
    hlines!(ax1a, [0.0]; color = (:black, 0.15), linewidth = 0.8, linestyle = :dash)
    axislegend(ax1a; position = :rt, labelsize = 10, nbanks = 2, framevisible = true)

    # Green panel
    lines!(ax1b, t_us_g, Vg .* 1e3;
           color = (:darkgreen, 0.20), linewidth = 0.8, label = "Raw")
    lines!(ax1b, t_us_g, Vg_f .* 1e3;
           color = :darkgreen, linewidth = 1.6, label = "Filtered")
    scatter!(ax1b, zc_green .* 1e6, fill(-yg_amp * 1e3 * 0.85, length(zc_green));
             color = :green, markersize = 5, marker = :dtriangle,
             label = "Zero crossings ($(length(zc_green)))")
    scatter!(ax1b, t_green[pk_green] .* 1e6, Vg_f[pk_green] .* 1e3;
             color = :black, markersize = 9, marker = :utriangle,
             label = "Peaks (N = $(round(Int, N_green)))")
    hlines!(ax1b, [0.0]; color = (:black, 0.15), linewidth = 0.8, linestyle = :dash)
    axislegend(ax1b; position = :rt, labelsize = 10, nbanks = 2, framevisible = true)

    Label(fig1[1, 1], "Raw Interference Signals — bandpass-filtered overlay";
          fontsize = 15, font = :bold, tellwidth = false)

    save(joinpath(DIR, "wavemeter_fig1.png"), fig1; px_per_unit = 1)
    println("Saved wavemeter_fig1.png")

    # ── Figure 2: Instantaneous frequency ────────────────────────────────────
    fig2 = Figure(size = (1200, 800))
    ax2  = Axis(fig2[1, 1];
                title  = "Instantaneous Frequency vs Time\n(from zero-crossing half-periods of bandpass-filtered signal)",
                xlabel = "Time (µs)",
                ylabel = "Instantaneous frequency (kHz)")

    scatter!(ax2, t_mid_r[mask_r] .* 1e6, f_inst_r[mask_r] ./ 1e3;
             color = :red, markersize = 5, alpha = 0.7,
             label = @sprintf("Red  (median = %.0f kHz)", med_fr / 1e3))
    scatter!(ax2, t_mid_g[mask_g] .* 1e6, f_inst_g[mask_g] ./ 1e3;
             color = :green, markersize = 5, alpha = 0.7,
             label = @sprintf("Green (median = %.0f kHz)", med_fg / 1e3))
    hlines!(ax2, [med_fr / 1e3];
            color = (:red, 0.5), linestyle = :dash, linewidth = 1.5)
    hlines!(ax2, [med_fg / 1e3];
            color = (:green, 0.5), linestyle = :dash, linewidth = 1.5)
    axislegend(ax2; position = :rt)

    save(joinpath(DIR, "wavemeter_fig2.png"), fig2; px_per_unit = 1)
    println("Saved wavemeter_fig2.png")

    # ── Figure 2b: Mirror velocity and position ───────────────────────────────
    fig2b = Figure(size = (1200, 800))

    ax_v = Axis(fig2b[1, 1];
                title  = "Mirror Velocity vs Time (from red channel zero crossings)",
                xlabel = "Time (µs)",
                ylabel = "Mirror velocity (mm/s)",
                xticklabelsvisible = false)
    ax_p = Axis(fig2b[2, 1];
                xlabel = "Time (µs)",
                ylabel = "Mirror displacement (µm)",
                title  = "Cumulative Mirror Displacement")
    linkxaxes!(ax_v, ax_p)
    rowgap!(fig2b.layout, 8)

    scatter!(ax_v, t_midpoints_vel[v_mask] .* 1e6, v_clean .* 1e3;
             color = :firebrick, markersize = 5, alpha = 0.8,
             label = @sprintf("v (median = %.1f mm/s)", median(v_clean)*1e3))
    hlines!(ax_v, [median(v_clean) * 1e3];
            color = (:firebrick, 0.5), linestyle = :dash, linewidth = 1.5,
            label = "Median")
    axislegend(ax_v; position = :rt)

    lines!(ax_p, t_midpoints_vel .* 1e6, position .* 1e6;
           color = :steelblue, linewidth = 2,
           label = @sprintf("Total travel = %.2f µm", position[end]*1e6))
    axislegend(ax_p; position = :lt)

    Label(fig2b[0, 1], "Mirror Kinematics (derived from red channel)";
          fontsize = 14, font = :bold, tellwidth = false)

    save(joinpath(DIR, "wavemeter_fig2b.png"), fig2b; px_per_unit = 1)
    println("Saved wavemeter_fig2b.png")

    # ── Figure 3: Cumulative fringe count ─────────────────────────────────────
    fig3 = Figure(size = (1200, 800))
    ax3  = Axis(fig3[1, 1];
                title  = "Cumulative Fringe Count vs Time",
                xlabel = "Time (µs)",
                ylabel = "Cumulative fringes")

    lines!(ax3, zc_red   .* 1e6, cum_red;
           color = :red,   linewidth = 2,
           label = "Red  — N_red = $(round(Int, N_red))")
    lines!(ax3, zc_green .* 1e6, cum_green;
           color = :green, linewidth = 2,
           label = "Green — N_green = $(round(Int, N_green))")

    x_ann = minimum(zc_red) * 1e6 + 5.0
    y_ann = maximum(cum_green) * 0.5
    text!(ax3, x_ann, y_ann;
          text = @sprintf("N_red/N_green = %.4f\nλ_green = %.1f nm",
                          N_red / N_green, lambda_green_nm),
          fontsize = 13)
    axislegend(ax3; position = :lt)

    save(joinpath(DIR, "wavemeter_fig3.png"), fig3; px_per_unit = 1)
    println("Saved wavemeter_fig3.png")

    # ── Summary ───────────────────────────────────────────────────────────────
    println()
    println("----------------------------------------")
    println("Wavemeter Analysis Results")
    println("----------------------------------------")
    @printf "Red  fringes  : N_red   = %d\n" round(Int, N_red)
    @printf "Green fringes : N_green = %d\n" round(Int, N_green)
    @printf "Ratio N_red/N_green = %.5f\n"   N_red / N_green
    println("λ_green = $(round(lambda_green_nm, digits=2)) ± $(round(Dlambda_green_nm, digits=2)) nm")
    println("Known green He-Ne: 543.5 nm (for comparison)")
    println("----------------------------------------")
    println()
    println("Notes:")
    @printf "  Zero-crossing counts: N_red_zc = %.1f, N_green_zc = %.1f\n" N_red_zc N_green_zc
    println("  Peak counting used as primary method (robust to digitization noise).")
    @printf "  Bandpass filter: %d–%d kHz\n" round(Int, f_lo/1e3) round(Int, f_hi/1e3)
    @printf "  Median freq: red = %.1f kHz, green = %.1f kHz\n" med_fr/1e3 med_fg/1e3
    @printf "  λ_green from freq ratio: %.2f nm\n" 632.8 / (med_fg / med_fr)
    println()
    println("Mirror Velocity (from red reference channel)")
    println("  ----------------------------------------")
    @printf "  Min  velocity : %.2f mm/s\n"  minimum(v_clean) * 1e3
    @printf "  Max  velocity : %.2f mm/s\n"  maximum(v_clean) * 1e3
    @printf "  Mean velocity : %.2f mm/s\n"  mean(v_clean)    * 1e3
    @printf "  Median vel.   : %.2f mm/s\n"  median(v_clean)  * 1e3
    @printf "  Total mirror travel : %.2f µm\n" position[end]  * 1e6
    println("  ----------------------------------------")
end

main()
