import os
import argparse
os.environ.setdefault('QT_QPA_PLATFORM', 'wayland')
import matplotlib
matplotlib.use('Qt5Agg')
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as manim
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

from physics import CornerSystem


def print_summary(csys):
    alpha_deg = np.degrees(csys.alpha)
    print("=" * 52)
    print("  Two Masses over a Frictionless Corner")
    print("  Rasinariu & Gangopadhyaya, Am. J. Phys. 84 (2016)")
    print("=" * 52)
    print(f"  Corner angle        α  = {alpha_deg:.1f}°")
    print(f"  String length       L  = {csys.L:.3f} m")
    print(f"  Mass (each)         m  = {csys.m * 1000:.1f} g")
    print(f"  Initial P position  w₀ = {csys.w0:.3f} m")
    print()
    print("  Theoretical Results")
    print("  " + "-" * 48)
    print(f"  Hanging angle       β  = α/2 = {np.degrees(csys.beta):.2f}°")
    print(f"  P acceleration     |ẅ| = g·sin(β) = {abs(csys.accel):.4f} m/s²")
    print(f"  Max tilt angle  θ_max  = {csys.theta_max_deg():.2f}°")
    print(f"  Simulation duration    = {csys.t_final():.4f} s")
    h0 = csys.L / 2 - csys.w0 * csys.sb
    print(f"  Initial hang length h₀ = {h0:.3f} m")
    print(f"  Final  hang length  h  = {csys.L / 2:.3f} m")
    print("=" * 52)


# ---------------------------------------------------------------------------
# Graphs
# ---------------------------------------------------------------------------

def make_graphs(csys):
    t_arr, geom = csys.simulate(n_points=500)

    w_arr = np.array([g[5] for g in geom])
    wdot_arr = csys.wdot(t_arr)
    z_arr = np.array([g[3][2] for g in geom])
    KE_arr = csys.m * wdot_arr ** 2
    PE_change = 2 * csys.m * csys.g * csys.sb * (w_arr - csys.w0)

    alpha_range = np.linspace(10, 170, 300)
    accel_theory = 9.81 * np.sin(np.radians(alpha_range / 2))
    theta_max_arr = np.array([
        CornerSystem(a, csys.L, csys.m).theta_max_deg() for a in alpha_range
    ])

    fig, axes = plt.subplots(2, 3, figsize=(16, 9))
    fig.suptitle(
        f"Corner Mass System  —  α = {np.degrees(csys.alpha):.0f}°, "
        f"L = {csys.L:.2f} m,  m = {csys.m * 1000:.0f} g",
        fontsize=13, fontweight='bold'
    )

    ax = axes[0, 0]
    ax.plot(t_arr, w_arr, 'b-', lw=2)
    ax.set_xlabel("Time  t  (s)")
    ax.set_ylabel("w  (m)")
    ax.set_title("Position of Midpoint P")
    ax.grid(True, alpha=0.3)
    ax.text(0.97, 0.97,
            f"ẅ = −{abs(csys.accel):.3f} m/s²",
            transform=ax.transAxes, ha='right', va='top', fontsize=9,
            bbox=dict(boxstyle='round', facecolor='lightblue', alpha=0.6))

    ax = axes[0, 1]
    ax.plot(t_arr, np.abs(wdot_arr), 'g-', lw=2)
    ax.set_xlabel("Time  t  (s)")
    ax.set_ylabel("|ẇ|  (m/s)")
    ax.set_title("Speed of Midpoint P  (linear)")
    ax.grid(True, alpha=0.3)
    v_final = abs(csys.wdot(t_arr[-1]))
    ax.annotate(f"v_f = {v_final:.3f} m/s",
                xy=(t_arr[-1], v_final),
                xytext=(t_arr[-1] * 0.6, v_final * 0.8),
                arrowprops=dict(arrowstyle='->', color='green'),
                fontsize=9, color='green')

    ax = axes[0, 2]
    ax.plot(t_arr, z_arr * 100, 'r-', lw=2, label="Mass A = Mass B")
    ax.set_xlabel("Time  t  (s)")
    ax.set_ylabel("Height  z  (cm)")
    ax.set_title("Height of Masses")
    ax.legend(fontsize=9)
    ax.grid(True, alpha=0.3)
    ax.text(0.05, 0.08,
            f"Δz = {(z_arr[-1] - z_arr[0]) * 100:.1f} cm",
            transform=ax.transAxes, fontsize=9,
            bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.7))

    ax = axes[1, 0]
    ax.plot(t_arr, KE_arr * 1e3, 'b-', lw=2, label="Total KE (A+B) = 2 × ½m|ẇ|²")
    ax.plot(t_arr, -PE_change * 1e3, 'r-', lw=2, label="PE released = 2mg·sin(β)·(w₀−w)")
    total = (KE_arr + PE_change) * 1e3
    ax.plot(t_arr, total, 'k--', lw=1.5, label=f"Total ΔE ≈ {np.max(np.abs(total)):.2e} mJ")
    ax.set_xlabel("Time  t  (s)")
    ax.set_ylabel("Energy  (mJ)")
    ax.set_title("Energy vs Time  (conservation check)")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    ax = axes[1, 1]
    ax.plot(alpha_range, accel_theory, 'b-', lw=2, label="|ẅ| = g·sin(α/2)")
    ax.axvline(np.degrees(csys.alpha), color='r', ls='--', lw=1.5,
               label=f"α = {np.degrees(csys.alpha):.0f}°")
    ax.axhline(abs(csys.accel), color='r', ls=':', lw=1.5,
               label=f"|ẅ| = {abs(csys.accel):.3f} m/s²")
    ax.scatter([np.degrees(csys.alpha)], [abs(csys.accel)],
               color='red', s=80, zorder=5)
    ax.set_xlabel("Corner angle  α  (°)")
    ax.set_ylabel("|ẅ|  (m/s²)")
    ax.set_title("Theoretical Acceleration vs Corner Angle")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    ax.set_xlim(0, 180)
    ax.set_ylim(0, 10)

    ax = axes[1, 2]
    ax.plot(alpha_range, theta_max_arr, 'm-', lw=2)
    ax.fill_between(alpha_range, theta_max_arr, 90,
                    alpha=0.15, color='green', label="String ascends (θ < θ_max)")
    ax.fill_between(alpha_range, 0, theta_max_arr,
                    alpha=0.15, color='red', label="String slides down (θ > θ_max)")
    ax.axvline(np.degrees(csys.alpha), color='k', ls='--', lw=1.5,
               label=f"Current α = {np.degrees(csys.alpha):.0f}°")
    th = csys.theta_max_deg()
    ax.scatter([np.degrees(csys.alpha)], [th], color='purple', s=80, zorder=5)
    ax.text(np.degrees(csys.alpha) + 3, th + 2, f"θ_max = {th:.1f}°",
            fontsize=9, color='purple')
    ax.set_xlabel("Corner angle  α  (°)")
    ax.set_ylabel("θ_max  (°)")
    ax.set_title("Max Table Tilt for Ascending String")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    ax.set_xlim(0, 180)
    ax.set_ylim(0, 95)

    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# 3-D Animation
# ---------------------------------------------------------------------------

def make_animation(csys):
    arm_len = csys.L * 0.65
    tf = csys.t_final()
    n_frames = 300
    t_frames = np.linspace(0, tf * 0.97, n_frames)
    all_geom = [csys.geometry(t) for t in t_frames]

    # Bounding box for axis limits
    all_pts = []
    for g in all_geom:
        all_pts.extend([g[0], g[1], g[2], g[3], g[4]])
    all_pts = np.array(all_pts)
    pad = 0.05
    x_lo, x_hi = all_pts[:, 0].min() - pad, all_pts[:, 0].max() + pad
    y_lo, y_hi = all_pts[:, 1].min() - pad, all_pts[:, 1].max() + pad
    z_lo, z_hi = all_pts[:, 2].min() - pad, max(all_pts[:, 2].max() + pad, 0.1)

    tip_A, tip_B = csys.arm_tip(arm_len)
    O = np.zeros(3)

    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')

    # Static: table surface
    tx = np.linspace(x_lo, x_hi, 2)
    ty = np.linspace(0, y_hi, 2)
    TXX, TYY = np.meshgrid(tx, ty)
    ax.plot_surface(TXX, TYY, np.zeros_like(TXX),
                    alpha=0.10, color='wheat', zorder=0)

    # Static: arms
    for tip in [tip_A, tip_B]:
        ax.plot3D([O[0], tip[0]], [O[1], tip[1]], [0.0, 0.0],
                  'k-', lw=5, solid_capstyle='round', zorder=4)

    # Corner label
    ax.scatter([0], [0], [0], color='black', s=80, zorder=6)
    ax.text(0.02, -0.04, 0.02, 'O', fontsize=12, fontweight='bold', color='black')

    # Dynamic: string segments
    line_hA, = ax.plot3D([], [], [], color='steelblue', lw=2.5, zorder=5)
    line_tbl, = ax.plot3D([], [], [], color='steelblue', lw=2.5,
                          ls='--', zorder=5)
    line_hB, = ax.plot3D([], [], [], color='steelblue', lw=2.5, zorder=5)

    # Dynamic: key points
    pt_P, = ax.plot3D([], [], [], 'o', color='gold', ms=10,
                      zorder=7, label='P (midpoint)')
    pt_mA, = ax.plot3D([], [], [], 'o', color='crimson', ms=16,
                       zorder=8, label='Mass A')
    pt_mB, = ax.plot3D([], [], [], 'o', color='royalblue', ms=16,
                       zorder=8, label='Mass B')
    pt_qA, = ax.plot3D([], [], [], 's', color='dimgray', ms=7, zorder=7)
    pt_qB, = ax.plot3D([], [], [], 's', color='dimgray', ms=7, zorder=7)

    # Dynamic: trajectory trails
    trail_len = 60
    trail_A, = ax.plot3D([], [], [], '-', color='crimson', lw=1, alpha=0.35)
    trail_B, = ax.plot3D([], [], [], '-', color='royalblue', lw=1, alpha=0.35)

    info = ax.text2D(
        0.02, 0.97, '', transform=ax.transAxes,
        fontsize=9, va='top',
        bbox=dict(boxstyle='round', facecolor='white', alpha=0.75)
    )

    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(y_lo, y_hi)
    ax.set_zlim(z_lo, z_hi)
    ax.set_xlabel("x  (m)", labelpad=4)
    ax.set_ylabel("y  (m)", labelpad=4)
    ax.set_zlabel("z  (m)", labelpad=4)
    ax.set_title(
        f"Two Masses over a Corner\n"
        f"α = {np.degrees(csys.alpha):.0f}°   "
        f"β = α/2 = {np.degrees(csys.beta):.1f}°   "
        f"|ẅ| = g·sin(β) = {abs(csys.accel):.3f} m/s²",
        fontsize=11
    )
    ax.view_init(elev=22, azim=-50)
    ax.legend(loc='upper right', fontsize=9)

    def _set3(line, pts):
        xs, ys, zs = zip(*[p for p in pts])
        line.set_data_3d(list(xs), list(ys), list(zs))

    def update(frame):
        P, Q_A, Q_B, mA, mB, w_t, h_t = all_geom[frame]

        _set3(line_hA, [mA, Q_A])
        _set3(line_tbl, [Q_A, P, Q_B])
        _set3(line_hB, [Q_B, mB])

        for pt, arr in [(pt_P, P), (pt_mA, mA), (pt_mB, mB),
                        (pt_qA, Q_A), (pt_qB, Q_B)]:
            pt.set_data_3d([arr[0]], [arr[1]], [arr[2]])

        i0 = max(0, frame - trail_len)
        for trail, idx in [(trail_A, 3), (trail_B, 4)]:
            xs = [all_geom[i][idx][0] for i in range(i0, frame + 1)]
            ys = [all_geom[i][idx][1] for i in range(i0, frame + 1)]
            zs = [all_geom[i][idx][2] for i in range(i0, frame + 1)]
            trail.set_data_3d(xs, ys, zs)

        t = t_frames[frame]
        info.set_text(
            f"t = {t * 1000:.1f} ms\n"
            f"w = {w_t * 100:.1f} cm\n"
            f"|ẇ| = {abs(csys.wdot(t)):.3f} m/s\n"
            f"h = {h_t * 100:.1f} cm"
        )

        return (line_hA, line_tbl, line_hB,
                pt_P, pt_mA, pt_mB, pt_qA, pt_qB,
                trail_A, trail_B, info)

    slow_factor = 10
    interval_ms = max(20, int(tf * 1000 * slow_factor / n_frames))
    ani = manim.FuncAnimation(
        fig, update, frames=n_frames,
        interval=interval_ms, blit=False, repeat=True
    )

    return fig, ani


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Simulation: two identical masses over a frictionless V-corner"
    )
    parser.add_argument('--alpha', type=float, default=90.0,
                        help="Corner angle α in degrees  (default: 90)")
    parser.add_argument('--length', type=float, default=1.0,
                        help="String length L in metres  (default: 1.0)")
    parser.add_argument('--mass', type=float, default=0.1,
                        help="Mass of each block in kg   (default: 0.1)")
    parser.add_argument('--w0', type=float, default=None,
                        help="Initial position of P from corner in m")
    args = parser.parse_args()

    csys = CornerSystem(
        alpha_deg=args.alpha,
        string_length=args.length,
        mass=args.mass,
        w0=args.w0
    )

    print_summary(csys)

    make_graphs(csys)
    _fig_anim, _ani = make_animation(csys)
    plt.show()


if __name__ == '__main__':
    main()
