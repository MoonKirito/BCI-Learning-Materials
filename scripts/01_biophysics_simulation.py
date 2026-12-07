"""
01_biophysics_simulation.py
---------------------------
Numerical biophysical simulations accompanying:
  notes/01_brain_anatomy_and_signal_propagation.md

Generates two publication-grade figures (combined in a 2-panel layout):
  Panel A: Exact RK4 solution of the Hodgkin-Huxley (1952) Action Potential vs.
           bi-exponential cortical EPSP, plus temporal summation under +/-3 ms jitter
           (explaining why EEG primarily reflects synchronized PSPs rather than APs).
  Panel B: Exact analytical Legendre-polynomial solution of the 4-shell concentric
           spherical head model (Brain, CSF, Skull, Scalp; Rush & Driscoll 1969;
           Nunez & Srinivasan 2006) showing ECoG vs. Scalp EEG spatial smearing
           (FWHM) and amplitude attenuation across brain-to-skull conductivity ratios
           (15:1, 33:1, 80:1; Oostendorp et al. 2000; McCann et al. 2019).

Run:
    python scripts/01_biophysics_simulation.py
"""

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from numpy.polynomial.legendre import legval


# ---------------------------------------------------------------------------
# 1. Hodgkin-Huxley (1952) Action Potential ODE Solver (RK4)
# ---------------------------------------------------------------------------
def hh_rates(V_rel: float):
    """Rate constants (ms^-1) using Hodgkin & Huxley (1952) depolarization V_rel = V - V_rest."""
    # Guard removable singularities at V_rel = 25 mV and V_rel = 10 mV
    if abs(V_rel - 25.0) < 1e-6:
        alpha_m = 1.0
    else:
        alpha_m = 0.1 * (25.0 - V_rel) / (np.exp((25.0 - V_rel) / 10.0) - 1.0)
    beta_m = 4.0 * np.exp(-V_rel / 18.0)

    alpha_h = 0.07 * np.exp(-V_rel / 20.0)
    beta_h = 1.0 / (np.exp((30.0 - V_rel) / 10.0) + 1.0)

    if abs(V_rel - 10.0) < 1e-6:
        alpha_n = 0.1
    else:
        alpha_n = 0.01 * (10.0 - V_rel) / (np.exp((10.0 - V_rel) / 10.0) - 1.0)
    beta_n = 0.125 * np.exp(-V_rel / 80.0)

    return alpha_m, beta_m, alpha_h, beta_h, alpha_n, beta_n


def simulate_hodgkin_huxley(t_end: float = 45.0, dt: float = 0.01):
    """Integrate the 1952 Hodgkin-Huxley squid giant axon equations shifted to V_rest = -65 mV."""
    C_m = 1.0       # uF / cm^2
    g_Na = 120.0    # mS / cm^2
    g_K = 36.0      # mS / cm^2
    g_L = 0.3       # mS / cm^2
    V_rest = -65.0  # mV
    E_Na = 115.0    # relative to V_rest (+50 mV absolute)
    E_K = -12.0     # relative to V_rest (-77 mV absolute)
    E_L = 10.613    # relative to V_rest (-54.387 mV absolute)

    t = np.arange(0.0, t_end + dt, dt)
    y = np.zeros((len(t), 4))  # [V_rel, m, h, n]

    # Steady-state initial conditions at V_rel = 0
    am0, bm0, ah0, bh0, an0, bn0 = hh_rates(0.0)
    y[0] = [0.0, am0 / (am0 + bm0), ah0 / (ah0 + bh0), an0 / (an0 + bn0)]

    def I_inj(ti: float) -> float:
        return 12.0 if 5.0 <= ti <= 6.0 else 0.0

    def rhs(ti: float, state: np.ndarray) -> np.ndarray:
        V, m, h, n = state
        am, bm, ah, bh, an, bn = hh_rates(V)
        I_Na = g_Na * (m ** 3) * h * (V - E_Na)
        I_K = g_K * (n ** 4) * (V - E_K)
        I_L = g_L * (V - E_L)
        dV = (I_inj(ti) - I_Na - I_K - I_L) / C_m
        dm = am * (1.0 - m) - bm * m
        dh = ah * (1.0 - h) - bh * h
        dn = an * (1.0 - n) - bn * n
        return np.array([dV, dm, dh, dn])

    for i in range(len(t) - 1):
        ti = t[i]
        yi = y[i]
        k1 = rhs(ti, yi)
        k2 = rhs(ti + 0.5 * dt, yi + 0.5 * dt * k1)
        k3 = rhs(ti + 0.5 * dt, yi + 0.5 * dt * k2)
        k4 = rhs(ti + dt, yi + dt * k3)
        y[i + 1] = yi + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

    V_abs = y[:, 0] + V_rest
    return t, V_abs


def cortical_epsp(t: np.ndarray, t0: float = 5.0, tau_r: float = 1.5, tau_d: float = 12.0, amp: float = 4.0):
    """Bi-exponential cortical EPSP waveform (mV depolarization above V_rest)."""
    dt_arr = np.maximum(t - t0, 0.0)
    raw = np.exp(-dt_arr / tau_d) - np.exp(-dt_arr / tau_r)
    raw[t < t0] = 0.0
    return amp * raw / np.max(raw)


# ---------------------------------------------------------------------------
# 2. Exact 4-Shell Concentric Spherical Head Model (Radial Dipole)
# ---------------------------------------------------------------------------
def solve_4shell_radial_dipole(
    thetas: np.ndarray,
    r_shells=(0.080, 0.082, 0.087, 0.092),  # meters: brain, CSF, skull, scalp
    sigmas=(0.33, 1.79, 0.010, 0.33),       # S/m:    brain, CSF, skull, scalp
    r_dipole: float = 0.078,                # meters (2 mm below pial surface)
    dipole_moment: float = 10e-9,           # A*m (10 nA*m cortical patch)
    n_max: int = 320,
):
    """
    Exact boundary-value solution of div(sigma * grad(Phi)) = -div(J_p)
    for a radial dipole at r = r_dipole on the z-axis in a 4-sphere head model.

    Returns:
      phi_cortex (uV): Potential at brain outer surface r = r1 (ECoG proxy)
      phi_scalp  (uV): Potential at scalp outer surface r = r4 (EEG proxy)
    """
    r1, r2, r3, r4 = r_shells
    s1, s2, s3, s4 = sigmas

    # Dimensionless shell radii normalized by scalp outer radius r4
    u1, u2, u3, u4 = r1 / r4, r2 / r4, r3 / r4, 1.0

    # Legendre coefficients evaluated at r1 (cortex) and r4 (scalp)
    coeff_cortex = np.zeros(n_max + 1)
    coeff_scalp = np.zeros(n_max + 1)

    for n in range(1, n_max + 1):
        # Unknown vector x = [a1, a2, b2, a3, b3, a4, b4]
        M = np.zeros((7, 7), dtype=np.float64)
        b = np.zeros(7, dtype=np.float64)

        # Scale each shell's basis cleanly around its own outer/inner radius
        # to stay well-conditioned up to n = 320 without overflow/underflow.
        # In shell k, Phi_k(u) = a_k * (u / u_outer_k)^n + b_k * (u_inner_k / u)^(n+1)
        # For shell 1 (inside u1): Phi_1(u) = src(u) + a_1 * (u / u1)^n
        # Evaluate dimensionless normalized ratios directly:
        r12 = u1 / u2
        r23 = u2 / u3
        r34 = u3 / u4

        # Primary dipole evaluated at u = u1:
        # V_prim(u1) = (p / (4*pi*s1*r1^2)) * n * (r_dipole / r1)^(n-1)
        src_val = (dipole_moment / (4.0 * np.pi * s1 * (r1 ** 2))) * n * ((r_dipole / r1) ** (n - 1))
        src_der = -(n + 1) * src_val / u1  # d/du at u1

        # Unknowns: [a1, a2, b2, a3, b3, a4, b4]
        # Shell 1: a1*(u/u1)^n
        # Shell 2: a2*(u/u2)^n + b2*(u1/u)^(n+1)
        # Shell 3: a3*(u/u3)^n + b3*(u2/u)^(n+1)
        # Shell 4: a4*(u/u4)^n + b4*(u3/u)^(n+1)

        # 1. Phi_1(u1) - Phi_2(u1) = -src_val
        M[0, 0] = 1.0
        M[0, 1] = -(r12 ** n)
        M[0, 2] = -1.0
        b[0] = -src_val

        # 2. s1*Phi_1'(u1) - s2*Phi_2'(u1) = -s1*src_der (multiply by u1)
        M[1, 0] = s1 * n
        M[1, 1] = -s2 * n * (r12 ** n)
        M[1, 2] = s2 * (n + 1)
        b[1] = -s1 * src_der * u1

        # 3. Phi_2(u2) - Phi_3(u2) = 0
        M[2, 1] = 1.0
        M[2, 2] = r12 ** (n + 1)
        M[2, 3] = -(r23 ** n)
        M[2, 4] = -1.0

        # 4. s2*Phi_2'(u2) - s3*Phi_3'(u2) = 0 (multiply by u2)
        M[3, 1] = s2 * n
        M[3, 2] = -s2 * (n + 1) * (r12 ** (n + 1))
        M[3, 3] = -s3 * n * (r23 ** n)
        M[3, 4] = s3 * (n + 1)

        # 5. Phi_3(u3) - Phi_4(u3) = 0
        M[4, 3] = 1.0
        M[4, 4] = r23 ** (n + 1)
        M[4, 5] = -(r34 ** n)
        M[4, 6] = -1.0

        # 6. s3*Phi_3'(u3) - s4*Phi_4'(u3) = 0 (multiply by u3)
        M[5, 3] = s3 * n
        M[5, 4] = -s3 * (n + 1) * (r23 ** (n + 1))
        M[5, 5] = -s4 * n * (r34 ** n)
        M[5, 6] = s4 * (n + 1)

        # 7. Phi_4'(u4) = 0 (multiply by u4)
        M[6, 5] = n
        M[6, 6] = -(n + 1) * (r34 ** (n + 1))

        sol = np.linalg.solve(M, b)
        a1, a4, b4 = sol[0], sol[5], sol[6]

        coeff_cortex[n] = src_val + a1
        coeff_scalp[n] = a4 + b4 * (r34 ** (n + 1))

    x_cos = np.cos(thetas)
    phi_cortex_uV = legval(x_cos, coeff_cortex) * 1e6  # V -> uV
    phi_scalp_uV = legval(x_cos, coeff_scalp) * 1e6    # V -> uV
    return phi_cortex_uV, phi_scalp_uV


def compute_fwhm_cm(arc_cm: np.ndarray, phi: np.ndarray) -> float:
    """Compute full width at half maximum (cm) for a symmetric profile peaking at arc=0."""
    half_val = 0.5 * phi[0]
    idx = np.where(phi <= half_val)[0]
    if len(idx) == 0:
        return float("nan")
    i = idx[0]
    # Linear interpolation for exact half-max crossing
    x0, x1 = arc_cm[i - 1], arc_cm[i]
    y0, y1 = phi[i - 1], phi[i]
    half_arc = x0 + (half_val - y0) * (x1 - x0) / (y1 - y0)
    return 2.0 * half_arc


def main():
    out_dir = Path(__file__).resolve().parent.parent / "assets" / "01_brain_anatomy_and_signal_propagation"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "fig4_biophysics_ap_epsp_and_volume_conduction.png"

    # Global clean publication style
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 11.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.9,
        "xtick.color": "#334155",
        "ytick.color": "#334155",
        "text.color": "#0F172A",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })

    fig = plt.figure(figsize=(14.5, 6.4), dpi=300)
    gs = GridSpec(2, 2, figure=fig, width_ratios=[1.05, 1.15], height_ratios=[1.15, 0.95],
                  wspace=0.28, hspace=0.42, left=0.06, right=0.97, top=0.88, bottom=0.10)

    fig.suptitle(
        "Quantitative Neurophysics: Cellular Signal Dynamics & 4-Shell Head Volume Conduction",
        fontsize=13.5, fontweight="bold", y=0.96, color="#0F172A"
    )

    # --- Panel A1: Single-Neuron AP (HH 1952) vs EPSP ---
    t, V_ap = simulate_hodgkin_huxley(t_end=42.0, dt=0.01)
    V_epsp = -65.0 + cortical_epsp(t, t0=5.0, tau_r=1.5, tau_d=12.0, amp=5.0)

    ax1 = fig.add_subplot(gs[0, 0])
    ax1.plot(t, V_ap, color="#DC2626", lw=2.0, label="Action Potential (HH 1952, ~1.5 ms, ~100 mV)")
    ax1.plot(t, V_epsp, color="#2563EB", lw=2.2, label="Cortical EPSP (~25 ms, ~5 mV)")
    ax1.axhline(-65.0, color="#94A3B8", ls="--", lw=0.9)
    ax1.text(39.5, -62.5, "V_rest = -65 mV", fontsize=8.5, color="#64748B", ha="right")

    ax1.annotate(
        "Brief spike (~1–2 ms)\nHard to overlap across\nasynchronous neurons",
        xy=(8.0, 10.0), xytext=(12.2, -10.0),
        fontsize=8.3, color="#991B1B",
        bbox=dict(boxstyle="round,pad=0.3", fc="#FEF2F2", ec="#FECACA", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.1)
    )
    ax1.annotate(
        "Slow synaptic wave (10–100 ms)\nSummates constructively",
        xy=(11.5, -60.0), xytext=(20.5, -42.0),
        fontsize=8.3, color="#1E40AF",
        bbox=dict(boxstyle="round,pad=0.3", fc="#EFF6FF", ec="#BFDBFE", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#2563EB", lw=1.1)
    )

    ax1.set_title("A. Action Potential vs. Excitatory Postsynaptic Potential")
    ax1.set_xlabel("Time (ms)")
    ax1.set_ylabel("Membrane Potential (mV)")
    ax1.set_xlim(0, 42)
    ax1.set_ylim(-85, 62)
    ax1.grid(True, ls=":", alpha=0.45, color="#CBD5E1")
    ax1.legend(loc="upper right", fontsize=8.2, frameon=True, facecolor="white", framealpha=0.92)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # --- Panel A2: Population Summation under +/- 4 ms Temporal Jitter ---
    ax2 = fig.add_subplot(gs[1, 0])
    rng = np.random.default_rng(42)
    n_neurons = 20
    jitters = rng.uniform(-4.5, 4.5, size=n_neurons)  # +/- 4.5 ms arrival jitter

    # Build extracellular-like normalized transients:
    # AP extracellular field is roughly biphasic/triphasic (~1 ms); EPSP is slow monophasic (~25 ms)
    t_pop = np.linspace(0.0, 42.0, 2100)
    ap_unit = np.exp(-0.5 * ((t_pop - 12.0) / 0.45) ** 2) - 0.85 * np.exp(-0.5 * ((t_pop - 13.0) / 0.6) ** 2)
    ap_unit /= np.max(np.abs(ap_unit))

    ap_sum = np.zeros_like(t_pop)
    epsp_sum = np.zeros_like(t_pop)
    for dt_j in jitters:
        ap_j = np.exp(-0.5 * ((t_pop - (12.0 + dt_j)) / 0.45) ** 2) - 0.85 * np.exp(-0.5 * ((t_pop - (13.0 + dt_j)) / 0.6) ** 2)
        ap_j /= np.max(np.abs(ap_j))
        ap_sum += ap_j

        ep_j = cortical_epsp(t_pop, t0=11.0 + dt_j, tau_r=1.5, tau_d=12.0, amp=1.0)
        epsp_sum += ep_j

    ap_avg = ap_sum / n_neurons
    epsp_avg = epsp_sum / n_neurons

    ax2.plot(t_pop, epsp_avg, color="#2563EB", lw=2.2,
             label=f"Summed EPSPs (N={n_neurons}, peak efficiency = {np.max(epsp_avg)*100:.0f}%)")
    ax2.plot(t_pop, ap_avg, color="#DC2626", lw=1.8,
             label=f"Summed Biphasic APs (N={n_neurons}, peak efficiency = {np.max(np.abs(ap_avg))*100:.0f}%)")
    ax2.axhline(0.0, color="#94A3B8", ls="--", lw=0.8)
    ax2.fill_between(t_pop, 0, epsp_avg, color="#2563EB", alpha=0.12)

    ax2.set_title("B. Population Temporal Summation (±4.5 ms Spike Jitter)")
    ax2.set_xlabel("Time (ms)")
    ax2.set_ylabel("Normalized Population Average")
    ax2.set_xlim(0, 42)
    ax2.set_ylim(-0.32, 1.38)
    ax2.grid(True, ls=":", alpha=0.45, color="#CBD5E1")
    ax2.legend(loc="upper right", fontsize=8.2, frameon=True, facecolor="white", framealpha=0.92)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # --- Panel C (Right Top): 4-Shell Head Model Spatial Smearing (Normalized) ---
    thetas = np.linspace(0.0, np.deg2rad(70.0), 400)
    r_brain, r_csf, r_skull, r_scalp = 0.080, 0.082, 0.087, 0.092
    arc_brain_cm = r_brain * thetas * 100.0
    arc_scalp_cm = r_scalp * thetas * 100.0

    # Solve for three skull conductivity benchmarks (Brain = 0.33, CSF = 1.79, Scalp = 0.33 S/m)
    ratios = [
        (15, 0.33 / 15.0, "#059669", "Scalp EEG (Brain:Skull = 15:1, Oostendorp 2000)"),
        (33, 0.33 / 33.0, "#2563EB", "Scalp EEG (Brain:Skull = 33:1, Standard)"),
        (80, 0.33 / 80.0, "#7C3AED", "Scalp EEG (Brain:Skull = 80:1, Rush & Driscoll 1969)"),
    ]

    ax3 = fig.add_subplot(gs[0, 1])
    phi_ctx_std, _ = solve_4shell_radial_dipole(
        thetas, sigmas=(0.33, 1.79, 0.33 / 33.0, 0.33)
    )
    fwhm_ctx = compute_fwhm_cm(arc_brain_cm, phi_ctx_std)

    ax3.plot(arc_brain_cm, phi_ctx_std / phi_ctx_std[0], color="#DC2626", lw=2.4,
             label=f"Cortical Surface / ECoG (FWHM = {fwhm_ctx:.2f} cm)")

    results_summary = [("ECoG (Cortex)", phi_ctx_std[0], fwhm_ctx, "#DC2626")]
    for ratio, s_skull, col, lbl in ratios:
        _, phi_sc = solve_4shell_radial_dipole(
            thetas, sigmas=(0.33, 1.79, s_skull, 0.33)
        )
        fwhm_sc = compute_fwhm_cm(arc_scalp_cm, phi_sc)
        ax3.plot(arc_scalp_cm, phi_sc / phi_sc[0], color=col, lw=2.0,
                 label=f"{lbl.split(',')[0]}, FWHM = {fwhm_sc:.2f} cm)")
        results_summary.append((f"EEG\n({ratio}:1)", phi_sc[0], fwhm_sc, col))

    ax3.axhline(0.5, color="#64748B", ls="--", lw=0.9)
    ax3.text(9.6, 0.53, "Half-Max (FWHM)", fontsize=8.5, color="#475569", ha="right")
    ax3.set_title("C. 4-Shell Head Model: Spatial Low-Pass Filtering (Smearing)")
    ax3.set_xlabel("Surface Arc Distance from Dipole Axis (cm)")
    ax3.set_ylabel("Normalized Potential  Φ / Φ_max")
    ax3.set_xlim(0, 10.0)
    ax3.set_ylim(-0.08, 1.08)
    ax3.grid(True, ls=":", alpha=0.45, color="#CBD5E1")
    ax3.legend(loc="upper right", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.92)
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)

    # --- Panel D (Right Bottom): Peak Amplitude Attenuation (ECoG vs Scalp EEG) ---
    ax4 = fig.add_subplot(gs[1, 1])
    labels = [r[0] for r in results_summary]
    peaks = [r[1] for r in results_summary]
    colors = [r[3] for r in results_summary]
    x_pos = np.arange(len(labels))

    bars = ax4.bar(x_pos, peaks, width=0.55, color=colors, alpha=0.88, edgecolor="#1E293B", linewidth=0.8)
    ax4.set_yscale("log")
    ax4.set_ylim(0.05, max(peaks) * 4.5)
    ax4.set_xticks(x_pos)
    ax4.set_xticklabels(labels, fontsize=9)
    ax4.set_ylabel("Peak Potential (μV, log scale)")
    ax4.set_title("D. Peak Signal Attenuation (10 nA·m Radial Dipole, 2 mm Depth)")
    ax4.grid(True, axis="y", ls=":", alpha=0.45, color="#CBD5E1")
    ax4.spines["top"].set_visible(False)
    ax4.spines["right"].set_visible(False)

    ecog_peak = peaks[0]
    for bar, val, (_, _, fwhm_val, _) in zip(bars, peaks, results_summary):
        atten = ecog_peak / val
        if atten <= 1.01:
            txt = f"{val:.1f} μV\n(1.0× ref)"
        else:
            txt = f"{val:.2f} μV\n({atten:.0f}× atten.)"
        ax4.text(
            bar.get_x() + bar.get_width() / 2.0,
            val * 1.25,
            txt,
            ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#0F172A"
        )

    fig.savefig(out_path, dpi=300)
    plt.close(fig)

    print(f"Saved figure to: {out_path}")
    for name, pk, fw, _ in results_summary:
        clean_name = name.replace("\n", " ")
        print(f"  {clean_name:16s} | Peak = {pk:7.2f} uV | FWHM = {fw:.2f} cm | Atten = {ecog_peak/pk:.1f}x")


if __name__ == "__main__":
    main()
