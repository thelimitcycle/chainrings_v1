"""Shared pitch-profile and power optimization used by Jupyter and CAD."""
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import LinearConstraint, minimize

PITCH = 12.7
TEETH = 48
RADIUS = PITCH / (2 * np.sin(np.pi / TEETH))
CADENCE = 90.3
ZERO_TORQUE_CADENCE = 259.6
CASES = {
    'convex': (0., None),
    'rounded': (.75, None),
    'smooth': (.75, 2.),
    'tight': (.95, 2.),
    'inner': (.75, 2.),
}


@dataclass
class Profile:
    angle: np.ndarray
    outline: np.ndarray
    lever: np.ndarray
    baseline: np.ndarray
    cadence: np.ndarray
    torque: np.ndarray

    @property
    def power(self):
        return self.torque.mean() * CADENCE * 2 * np.pi / 60

    @property
    def baseline_power(self):
        return self.baseline.mean() * CADENCE * 2 * np.pi / 60


def load_torque(path: str | Path):
    """Read one revolution and estimate bilateral torque by half-turn symmetry."""
    rows = np.loadtxt(path, skiprows=2, max_rows=360)
    if not np.array_equal(rows[:, 0], np.arange(360)):
        raise ValueError('Expected 360 consecutive crank-angle samples.')
    leg = rows[:, -1]
    return leg, leg + np.roll(leg, 180)


def optimize_power(path: str | Path, case: str = 'tight', *, teeth=TEETH,
                   mount_centers=None, mount_margin=0.) -> Profile:
    _, torque = load_torque(path)
    minimum_radius, maximum_radius = CASES[case]
    angle = np.arange(7200) / 20
    theta = np.deg2rad(angle)
    baseline = np.interp(angle, np.arange(361), np.r_[torque, torque[0]])
    if maximum_radius is None:
        outline, lever = _polygon(torque[:180], theta, minimum_radius)
    else:
        outline, lever = _smooth(
            baseline, theta, minimum_radius, maximum_radius,
            mount_centers=mount_centers, mount_margin=mount_margin,
            radius=PITCH / (2 * np.sin(np.pi / teeth)),
        )
    radius = PITCH / (2 * np.sin(np.pi / teeth))
    outline *= radius / RADIUS
    lever *= radius / RADIUS
    cadence = CADENCE * radius / lever
    predicted = baseline * (ZERO_TORQUE_CADENCE - cadence) / (ZERO_TORQUE_CADENCE - CADENCE)
    return Profile(angle, outline, lever, baseline, cadence, predicted)


def _directions(theta):
    return np.column_stack((np.cos(theta), np.sin(theta)))


def _solve(objective, gradient, initial, constraints, *, bounds=None, tolerance=1e-9):
    result = minimize(objective, initial, jac=gradient, bounds=bounds,
                      constraints=constraints, method='SLSQP',
                      options={'ftol': tolerance, 'maxiter': 2000})
    if not result.success:
        raise RuntimeError(result.message)
    return result.x


def _polygon(torque, theta, offset):
    count = len(torque)
    step = np.pi / count
    eye = np.eye(count)
    curvature = np.roll(eye, 1, axis=1) + np.roll(eye, -1, axis=1) - 2 * np.cos(step) * eye
    mean = (1 - offset) * step / (2 * np.tan(step / 2))
    h = _solve(
        lambda x: np.mean(torque / (x + offset)),
        lambda x: -torque / (count * (x + offset)**2),
        np.full(count, mean),
        [LinearConstraint(np.ones(count) / count, mean, mean),
         LinearConstraint(curvature, 0, np.inf)],
        bounds=[(CADENCE / ZERO_TORQUE_CADENCE - offset, None)] * count,
        tolerance=1e-12,
    )
    if np.min(curvature @ h) < -1e-9:
        raise RuntimeError('Polygon violates convexity.')
    h = np.tile(h, 2)
    nodes = np.arange(len(h)) * step
    vertices = h[:, None] * _directions(nodes)
    vertices += ((np.roll(h, -1) - h * np.cos(step)) / np.sin(step))[:, None] * _directions(nodes + np.pi / 2)
    perimeter = np.linalg.norm(np.roll(vertices, -1, axis=0) - vertices, axis=1).sum()
    if abs(perimeter + 2 * np.pi * offset - 2 * np.pi) > 1e-8:
        raise RuntimeError('Polygon violates the pitch perimeter.')
    interval = np.minimum((theta / step).astype(int), len(h) - 1)
    lever = np.einsum('ij,ij->i', vertices[interval], _directions(theta)) + offset
    if offset:
        arc_angles = (nodes[:, None] + np.linspace(0, step, 11)).ravel()
        vertices = np.repeat(vertices, 11, axis=0) + offset * _directions(arc_angles)
    return RADIUS * vertices, RADIUS * lever


def _smooth(torque, theta, minimum_radius, maximum_radius, *,
            mount_centers=None, mount_margin=0., radius=RADIUS):
    orders = np.arange(2, 42, 2)
    modes = np.tile(orders, 2)
    factor = 1 - modes**2

    def basis(angles):
        phase = angles[:, None] * orders
        return np.column_stack((np.cos(phase), np.sin(phase)))

    matrix = basis(theta)
    fit = matrix / factor
    angles = np.deg2rad(np.arange(1440) / 8)
    grid = basis(angles)
    constraints = [LinearConstraint(grid, minimum_radius - 1 + .0005, maximum_radius - 1 - .0005)]
    if mount_centers is not None:
        # Contain clearance disks around the bolt centers in the convex pitch body.
        # A half-turn symmetric curve must also contain the reflected disks.
        disk_support = np.abs(_directions(angles) @ np.asarray(mount_centers).T).max(axis=1) + mount_margin
        constraints.append(LinearConstraint(grid / factor, disk_support / radius - 1, np.inf))
    coefficients = _solve(
        lambda x: np.mean(torque / (1 + fit @ x)),
        lambda x: fit.T @ (-torque / (1 + fit @ x)**2) / len(theta),
        np.zeros(len(modes)),
        constraints,
    )
    rho = 1 + matrix @ coefficients
    error = np.sum(np.abs(coefficients) * modes**2) * np.deg2rad(.05)**2 / 8
    if rho.min() - error < minimum_radius or rho.max() + error > maximum_radius:
        raise RuntimeError('Curvature limits could not be certified between samples.')
    h = coefficients / factor
    lever = 1 + matrix @ h
    if lever.min() - np.sum(np.abs(h) * modes) * np.deg2rad(.025) < CADENCE / ZERO_TORQUE_CADENCE:
        raise RuntimeError('The profile violates the cadence ceiling.')
    phase = theta[:, None] * orders
    derivative = np.column_stack((-np.sin(phase), np.cos(phase))) @ (modes * h)
    outline = lever[:, None] * _directions(theta) + derivative[:, None] * _directions(theta + np.pi / 2)
    return RADIUS * outline, RADIUS * lever
