# Two-Color Michelson Wavemeter — Analysis Method

## Overview

A Michelson interferometer is used as a **wavemeter**: by simultaneously recording the interference fringe signals from two lasers (one of known wavelength, one unknown), the unknown wavelength can be determined from the ratio of fringe counts. The moving mirror travels the same physical distance for both beams, so the number of fringes each laser produces is directly tied to its wavelength.

---

## 1. Physics Principle

When the mirror of a Michelson interferometer moves by a distance $\Delta d$, the optical path difference changes by $2\Delta d$. Each time the path difference increases by one wavelength $\lambda$, the interference pattern completes one full fringe cycle. The total number of fringes observed is therefore:

$$N = \frac{2 \Delta d}{\lambda}$$

Since both lasers share the **same moving mirror**, $\Delta d$ is identical for both. Taking the ratio eliminates $\Delta d$ entirely:

$$\frac{N_\text{red}}{N_\text{green}} = \frac{\lambda_\text{green}}{\lambda_\text{red}}$$

Solving for the unknown green wavelength:

$$\boxed{\lambda_\text{green} = \lambda_\text{red} \times \frac{N_\text{red}}{N_\text{green}}}$$

with $\lambda_\text{red} = 632.8\ \text{nm}$ (He-Ne reference laser, known).

---

## 2. Data Acquisition

Both channels are recorded simultaneously by an oscilloscope:

| Channel | Laser | File |
|---------|-------|------|
| CH1 | Red He-Ne reference, $\lambda = 632.8\ \text{nm}$ | `Chanel1 red .CSV` |
| CH2 | Green He-Ne unknown | `Chanel2 green .CSV` |

Each file contains 10,000 samples at $\Delta t = 10\ \text{ns}$ (100 MHz), spanning $-21.6\ \mu\text{s}$ to $+78.4\ \mu\text{s}$ — a total window of $T = 100\ \mu\text{s}$.

---

## 3. Preprocessing — Baseline Subtraction

Each raw voltage signal carries a DC offset from the detector bias. We remove it by subtracting the signal mean:

$$V(t) \leftarrow V(t) - \langle V \rangle$$

This centers the fringe oscillation around zero, which is required for zero-crossing detection to work correctly.

**Green channel note:** The green channel has coarse digitization — the ADC resolves only ~1 mV steps on an ~8 mV swing. After mean subtraction, the quantization staircase produces roughly **3× too many zero crossings** on the raw signal, giving a nonsensical result (~180 nm) if crossings are counted directly. A bandpass filter is required before detection.

---

## 4. Bandpass Filtering

We apply an **FFT-based rectangular bandpass filter** in the range $f_\text{lo} = 50\ \text{kHz}$ to $f_\text{hi} = 700\ \text{kHz}$:

$$\tilde{V}_\text{filtered}(f) = \tilde{V}(f) \cdot \mathbf{1}_{[f_\text{lo},\, f_\text{hi}]}(f)$$

where $\tilde{V}(f) = \mathcal{F}\{V(t)\}$ is the discrete Fourier transform and $\mathbf{1}$ is the indicator (box) function. The filtered signal is recovered by the inverse FFT.

This removes:
- **DC offset and low-frequency drift** (below 50 kHz)
- **Quantization noise** — the 1 mV staircase steps are broadband and appear across all frequencies; the filter suppresses their contribution outside the fringe band

The fringe frequencies for this experiment are centered around:
- Red channel: ~332 kHz
- Green channel: ~380 kHz

Both fall well within the passband.

---

## 5. Fringe Counting

### 5a. Zero-Crossing Detection

A **zero crossing** occurs when the filtered signal changes sign between consecutive samples $i$ and $i+1$:

$$V_\text{f}[i] \cdot V_\text{f}[i+1] < 0$$

The exact crossing time is found by **linear interpolation** between the two bracketing samples:

$$t_\text{cross} = t_i + \frac{-V_\text{f}[i]}{V_\text{f}[i+1] - V_\text{f}[i]} \cdot \Delta t$$

Each complete fringe cycle produces **two** zero crossings (one rising, one falling), so:

$$N_\text{fringes}^{(\text{ZC})} = \frac{N_\text{crossings}}{2}$$

### 5b. Peak Counting (Primary Method)

Zero-crossing counting is sensitive to amplitude modulation — if the fringe envelope dips near zero (e.g., due to beam misalignment), a single fringe can produce 0 or 4 crossings instead of 2. **Peak counting** is more robust.

We identify a sample index $i$ as a peak if:

$$V_\text{f}[i] > V_\text{f}[i-1], \quad V_\text{f}[i] \geq V_\text{f}[i+1], \quad V_\text{f}[i] > \theta \cdot \max|V_\text{f}|$$

where the amplitude threshold $\theta = 0.15$ (15% of peak amplitude) rejects noise bumps. A minimum-spacing filter is also applied: peaks closer than $1/3$ of the median inter-peak spacing are merged, discarding any residual quantization artifacts.

Each detected peak = one fringe. The final fringe counts are:

$$N_\text{red} = 33, \qquad N_\text{green} = 38$$

---

## 6. Wavelength Calculation

Substituting the measured fringe counts into the wavemeter equation:

$$\lambda_\text{green} = 632.8\ \text{nm} \times \frac{33}{38} = \mathbf{549.5\ \text{nm}}$$

For comparison, the known green He-Ne line is $543.5\ \text{nm}$.

---

## 7. Instantaneous Frequency

The time between consecutive zero crossings is a **half-period** $T_{1/2}$. The instantaneous frequency at the midpoint of that interval is:

$$f_\text{inst}(t_\text{mid}) = \frac{1}{2\, T_{1/2}}$$

where $t_\text{mid} = (t_i + t_{i+1})/2$.

This quantity reveals the **velocity chirp** of the moving mirror — if the mirror accelerates or decelerates during the scan, $f_\text{inst}$ will drift over time. A flat $f_\text{inst}$ vs. time curve indicates constant mirror velocity.

For this dataset:
- Red median: $f_\text{red} \approx 332\ \text{kHz}$
- Green median: $f_\text{green} \approx 380\ \text{kHz}$

The mirror velocity can be inferred from either channel:

$$v_\text{mirror} = \frac{f \cdot \lambda}{2}$$

---

## 8. Uncertainty Analysis

Three independent sources of uncertainty contribute to $\Delta\lambda_\text{green}$.

### (a) Integer fringe-count uncertainty

Fringe counting is inherently discrete — the mirror may start or stop mid-fringe, so each channel carries an uncertainty of $\Delta N = 1$ fringe.

### (b) Sampling-rate boundary uncertainty

Each zero crossing (and hence each peak boundary) is located to within $\pm \Delta t / 2 = \pm 5\ \text{ns}$. Over the full scan, this contributes roughly $\pm 1$ effective fringe per channel. Combined in quadrature with (a):

$$\Delta N_\text{eff} = \sqrt{(\Delta N_\text{count})^2 + (\Delta N_\text{sampling})^2} = \sqrt{1^2 + 1^2} = \sqrt{2}$$

### (c) Reference wavelength uncertainty

The He-Ne reference laser wavelength is known to $\Delta\lambda_\text{red} = 0.001\ \text{nm}$ from the manufacturer specification.

### Total propagated uncertainty

From $\lambda_\text{green} = \lambda_\text{red} \cdot (N_\text{red} / N_\text{green})$, standard error propagation gives:

$$\frac{\Delta\lambda_\text{green}}{\lambda_\text{green}} = \sqrt{
  \left(\frac{\Delta N_\text{red}}{N_\text{red}}\right)^2 +
  \left(\frac{\Delta N_\text{green}}{N_\text{green}}\right)^2 +
  \left(\frac{\Delta\lambda_\text{red}}{\lambda_\text{red}}\right)^2
}$$

Substituting $\Delta N = \sqrt{2}$, $N_\text{red} = 33$, $N_\text{green} = 38$:

$$\Delta\lambda_\text{green} = 549.5\ \text{nm} \times \sqrt{
  \left(\frac{\sqrt{2}}{33}\right)^2 +
  \left(\frac{\sqrt{2}}{38}\right)^2 +
  \left(\frac{0.001}{632.8}\right)^2
}$$

$$\Delta\lambda_\text{green} \approx \mathbf{31.2\ \text{nm}}$$

The dominant contribution is the small fringe count (~33–38 fringes), which gives a ~4% relative uncertainty per channel. The reference wavelength term is negligible ($< 0.001\%$).

---

## 9. Mirror Velocity and Position

Because each half-period of the fringe signal corresponds to the mirror moving exactly $\lambda/4$, the zero-crossing times from the red channel give a direct, time-resolved measurement of the mirror velocity throughout the scan.

### 9a. Velocity from half-periods

During one half-period $T_{1/2}$ the optical path difference changes by $\lambda_\text{red}$, which means the mirror physically moves $\lambda_\text{red}/2$. Therefore the instantaneous mirror speed at the midpoint of each half-period is:

$$v(t_\text{mid}) = \frac{\lambda_\text{red}/2}{T_{1/2}} = \frac{\lambda_\text{red}}{2\, T_{1/2}}$$

where $T_{1/2} = t_{i+1} - t_i$ is the time between consecutive zero crossings and $t_\text{mid} = (t_i + t_{i+1})/2$.

Note the relationship to instantaneous frequency $f_\text{inst} = 1/(2\,T_{1/2})$:

$$v = \lambda_\text{red} \cdot f_\text{inst} = \frac{\lambda_\text{red}}{2\, T_{1/2}}$$

In code (using the red reference channel):

```julia
half_periods_red = diff(zc_red)
t_midpoints_vel  = zc_red[1:end-1] .+ half_periods_red ./ 2

v_mirror = LAMBDA_RED ./ (2.0 .* half_periods_red)   # m/s
```

### 9b. Mirror position by integration

Each half-period the mirror advances by exactly $\lambda_\text{red}/2$. Summing these increments gives the cumulative mirror displacement from the start of the scan:

$$x_n = \sum_{k=1}^{n} \frac{\lambda_\text{red}}{2}= n \cdot \frac{\lambda_\text{red}}{2}$$

This is exact — no numerical integration error — because every half-period corresponds to the same fixed displacement regardless of mirror speed.

```julia
position = cumsum(fill(LAMBDA_RED / 2.0, length(half_periods_red)))   # meters
```

Each step is exactly $\lambda_\text{red}/2 = 316.4\ \text{nm}$, so with 64 half-periods the total mirror travel is $64 \times 316.4\ \text{nm} \approx 20.25\ \mu\text{m}$.

### 9c. Results

From the measured data:

| Quantity | Value |
|----------|-------|
| Min mirror velocity | 205.0 mm/s |
| Max mirror velocity | 215.4 mm/s |
| Mean mirror velocity | 209.9 mm/s |
| Median mirror velocity | 210.1 mm/s |
| Total mirror travel | 20.25 µm |

The velocity is remarkably stable (variation < 5%), confirming that the mirror moves at nearly constant speed during the scan — a prerequisite for a valid wavemeter measurement. Any significant velocity chirp would indicate mechanical instability and could bias the fringe ratio.

### 9d. Printed output

```
Mirror Velocity (from red reference channel)
  ----------------------------------------
  Min  velocity : 204.98 mm/s
  Max  velocity : 215.42 mm/s
  Mean velocity : 209.88 mm/s
  Median vel.   : 210.14 mm/s
  Total mirror travel : 20.25 µm
  ----------------------------------------
```

---

## 10. Results Summary

| Quantity | Value |
|----------|-------|
| $N_\text{red}$ | 33 fringes |
| $N_\text{green}$ | 38 fringes |
| $N_\text{red}/N_\text{green}$ | 0.86842 |
| $\lambda_\text{green}$ (measured) | $549.5 \pm 31.2\ \text{nm}$ |
| $\lambda_\text{green}$ (known) | $543.5\ \text{nm}$ |
| Discrepancy | $6.0\ \text{nm}$ ($< 1\sigma$) |

The known value lies well within the $\pm 1\sigma$ uncertainty band, confirming the measurement is consistent with the green He-Ne line.

---

## 10. Figures

| Figure | Content |
|--------|---------|
| `wavemeter_fig1.png` | Raw and bandpass-filtered interference signals for both channels. Zero crossings marked as downward triangles along the bottom; fringe peaks marked as upward triangles. |
| `wavemeter_fig2.png` | Instantaneous frequency vs. time for both channels, showing mirror velocity variation (chirp). Dashed lines indicate the median frequency of each channel. |
| `wavemeter_fig2b.png` | Two-panel mirror kinematics figure. Top: mirror velocity (mm/s) vs. time derived from red channel zero-crossing half-periods. Bottom: cumulative mirror displacement (µm) vs. time, computed by summing $\lambda_\text{red}/2$ increments. |
| `wavemeter_fig3.png` | Cumulative fringe count vs. time. The constant slope of each curve confirms that the fringe-count ratio $N_\text{red}/N_\text{green}$ is stable throughout the scan, as required for a valid wavemeter measurement. |
