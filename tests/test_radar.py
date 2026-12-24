import numpy as np
from pc.propagation import R_EARTH
from pc.radar import (OMEGA_EARTH, radar_jacobian, radar_measurement,
                      radar_residual, station_frame)


def test_object_at_zenith():
    lat, lon = np.radians(45.0), np.radians(10.0)
    r_station, axes = station_frame(lat, lon, 0.0)
    state = np.r_[r_station + 500e3 * axes[2], np.zeros(3)]          # 500 km à la verticale
    rho, _, el = radar_measurement(state, 0.0, lat, lon)
    assert abs(rho - 500e3) < 1e-6 and abs(el - np.pi / 2) < 1e-6    # arcsin peu précis près de 90°


def test_azimuth_north_and_east():
    lat, lon = 0.3, 0.2
    r_station, axes = station_frame(lat, lon, 0.0)
    north = np.r_[r_station + 100e3 * axes[1] + 10e3 * axes[2], np.zeros(3)]
    east = np.r_[r_station + 100e3 * axes[0] + 10e3 * axes[2], np.zeros(3)]
    az_north = radar_measurement(north, 0.0, lat, lon)[1]
    assert min(az_north, 2 * np.pi - az_north) < 1e-9                # 0 et 2 pi sont le même azimut
    assert abs(radar_measurement(east, 0.0, lat, lon)[1] - np.pi / 2) < 1e-9


def test_station_rotates_with_earth():
    t = (np.pi / 2) / OMEGA_EARTH                                    # quart de tour
    r0, _ = station_frame(0.0, 0.0, 0.0)
    r1, _ = station_frame(0.0, 0.0, t)
    assert np.allclose(r0, [R_EARTH, 0, 0]) and np.allclose(r1, [0, R_EARTH, 0], atol=1e-6)


def test_jacobian_range_row_is_line_of_sight():
    lat, lon = 0.1, 0.0
    state = np.array([7000e3, 300e3, 800e3, 0.0, 7.5e3, 0.0])
    r_station, _ = station_frame(lat, lon, 0.0)
    H = radar_jacobian(state, 0.0, lat, lon)
    d = state[:3] - r_station
    assert np.allclose(H[0, :3], d / np.linalg.norm(d), atol=1e-8)  # dérivée de la distance = direction de visée
    assert np.allclose(H[:, 3:], 0.0)                                # le radar ne voit pas la vitesse


def test_azimuth_residual_wraps():
    y = radar_residual([1.0, np.radians(0.1), 0.2], [1.0, np.radians(359.9), 0.2])
    assert abs(y[1] - np.radians(0.2)) < 1e-12