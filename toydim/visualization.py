"""
Visualization utilities for ToyDIM simulation results.

All functions accept the dict returned by MultibodySystem.run().
"""

from __future__ import annotations
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, FFMpegWriter


def plot_trajectories(result: dict, body_names: list[str],
                      projections: list[tuple[str, str]] | None = None,
                      title: str = "Centre-of-mass trajectories") -> None:
    """2-D projections of body CoM trajectories.

    projections: list of ('x','y'), ('y','z'), ('x','z') — default: all three.
    """
    if projections is None:
        projections = [('y', 'z'), ('x', 'z'), ('x', 'y')]

    axis_idx = {'x': 0, 'y': 1, 'z': 2}
    n = len(projections)
    fig, axes = plt.subplots(1, n, figsize=(5 * n, 4))
    if n == 1:
        axes = [axes]

    for ax, (ha, va) in zip(axes, projections):
        ai, bi = axis_idx[ha], axis_idx[va]
        for name in body_names:
            r = result[name]['r']
            ax.plot(r[:, ai], r[:, bi], label=name)
        ax.set_xlabel(ha)
        ax.set_ylabel(va)
        ax.legend(fontsize=8)
        ax.set_aspect('equal', adjustable='datalim')

    fig.suptitle(title)
    plt.tight_layout()
    plt.show()


def plot_velocities(result: dict, body_names: list[str],
                    title: str = "Speed |v(t)|") -> None:
    """Speed (|v|) vs time for each body."""
    t = result['t']
    fig, ax = plt.subplots(figsize=(8, 4))
    for name in body_names:
        v = result[name]['vel']
        speed = np.linalg.norm(v, axis=1)
        ax.plot(t, speed, label=name)
    ax.set_xlabel('t [s]')
    ax.set_ylabel('|v|  [m/s]')
    ax.set_title(title)
    ax.legend(fontsize=8)
    plt.tight_layout()
    plt.show()


def plot_constraint_error(result: dict,
                          title: str = "Constraint violation ‖Φ‖") -> None:
    """Plot constraint error over integration steps."""
    err = result.get('err', np.array([]))
    if err.size == 0:
        print("No constraint error data in result.")
        return
    fig, ax = plt.subplots(figsize=(8, 3))
    ax.semilogy(err, color='tab:red')
    ax.set_xlabel('ODE step')
    ax.set_ylabel('‖Φ‖')
    ax.set_title(title)
    plt.tight_layout()
    plt.show()


def animate_3d(result: dict, body_names: list[str],
               point_names: dict[str, list[str]] | None = None,
               sphere_radius: float = 0.08,
               fps: int = 30,
               save_path: str | None = None) -> FuncAnimation:
    """3-D sphere animation of body CoM and optional attachment points.

    point_names: {body_name: [point_name, ...]} to include extra points.
    save_path:   if given, saves to .mp4 via FFMpeg (requires ffmpeg).
    """
    from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

    if point_names is None:
        point_names = {}

    # Collect all trajectories
    tracks: list[np.ndarray] = []
    radii:  list[float]      = []
    for name in body_names:
        tracks.append(result[name]['r'])
        radii.append(sphere_radius)
        for pn in point_names.get(name, []):
            tracks.append(result[name][pn])
            radii.append(sphere_radius * 0.8)

    n_frames = len(result['t'])

    # World bounds
    all_pts = np.vstack([tr for tr in tracks])
    margin  = sphere_radius * 2
    lo = all_pts.min(axis=0) - margin
    hi = all_pts.max(axis=0) + margin

    fig = plt.figure(figsize=(7, 7))
    ax  = fig.add_subplot(111, projection='3d')
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])
    ax.set_zlim(lo[2], hi[2])
    ax.set_xlabel('x');  ax.set_ylabel('y');  ax.set_zlabel('z')

    # Sphere mesh
    u = np.linspace(0, 2 * np.pi, 12)
    v = np.linspace(0, np.pi, 8)
    xs = np.outer(np.cos(u), np.sin(v))
    ys = np.outer(np.sin(u), np.sin(v))
    zs = np.outer(np.ones_like(u), np.cos(v))

    surfs = []
    for tr, r in zip(tracks, radii):
        c = tr[0]
        surf = ax.plot_surface(r * xs + c[0], r * ys + c[1], r * zs + c[2],
                               alpha=0.7, linewidth=0)
        surfs.append(surf)

    time_text = ax.text2D(0.02, 0.95, '', transform=ax.transAxes)

    def _update(frame: int):
        for surf in surfs:
            surf.remove()
        surfs.clear()
        for tr, r in zip(tracks, radii):
            c = tr[min(frame, len(tr) - 1)]
            surf = ax.plot_surface(r * xs + c[0], r * ys + c[1], r * zs + c[2],
                                   alpha=0.7, linewidth=0)
            surfs.append(surf)
        time_text.set_text(f't = {result["t"][frame]:.3f} s')
        return surfs + [time_text]

    # Sub-sample frames to reach target fps
    stride = max(1, n_frames // (fps * 10))
    frames = list(range(0, n_frames, stride))
    interval = 1000.0 / fps

    anim = FuncAnimation(fig, _update, frames=frames,
                         interval=interval, blit=False)

    if save_path is not None:
        writer = FFMpegWriter(fps=fps, bitrate=1800)
        anim.save(save_path, writer=writer)
        print(f"Animation saved to {save_path}")

    plt.tight_layout()
    return anim
