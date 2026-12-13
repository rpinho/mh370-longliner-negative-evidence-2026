"""Permanent regression & unit tests for MH370 longliner negative-evidence pipeline."""

from __future__ import annotations

import numpy as np
import pytest

from src.arc import candidate_arc_points, cell_area_km2, seventh_arc_lon
from src.data_io import (
    EffortGrid,
    N_CELLS,
    TARGET_MONTHS,
    decode_cwp_grid,
    grid_cell_areas_km2,
    latlon_to_cell_index,
)
from src.models import run_model_a, run_model_b, run_model_c, sea_state_visibility
from src.nulls import run_pre_unblinding_nulls
from src.plume import PlumeResult


def _dummy_plume(n_arc: int = 5) -> PlumeResult:
    lats = np.linspace(-20.0, -40.0, n_arc)
    lons = seventh_arc_lon(lats)
    occ = np.zeros((n_arc, 4, N_CELLS), dtype=np.float64)
    for a in range(n_arc):
        idx = latlon_to_cell_index(float(lats[a]) - 0.1, float(lons[a]))
        assert idx is not None
        occ[a, :, idx] = 1.0
    return PlumeResult(
        lats=lats,
        lons=lons,
        months=TARGET_MONTHS,
        occupancy=occ,
        centroid_lat=np.repeat(lats[:, None], 4, axis=1),
        centroid_lon=np.repeat(lons[:, None], 4, axis=1),
        windage=0.02,
        engine="synthetic_unit_test",
    )


def test_seventh_arc_waypoints() -> None:
    """Verify 7th arc longitudes match ATSB reference waypoints within 0.6 deg."""
    assert abs(float(seventh_arc_lon(-20.0)) - 103.5) < 0.6
    assert abs(float(seventh_arc_lon(-30.0)) - 97.6) < 0.6
    assert abs(float(seventh_arc_lon(-34.5)) - 93.7) < 0.6
    assert abs(float(seventh_arc_lon(-38.0)) - 88.2) < 0.6
    lats, lons = candidate_arc_points(-40.0, -20.0, 1.0)
    assert len(lats) == 21
    assert np.all(np.diff(lons) < 0.0)  # Arc curves monotonically westward going south


def test_cwp_grid_decoding() -> None:
    """Verify FAO/IOTC 7-digit CWP grid code decoding for 5x5 and 1x1 SE/NE squares."""
    b5 = decode_cwp_grid("6225095")
    assert b5.grid_deg == 5.0
    assert (b5.lat_south, b5.lat_north) == (-30.0, -25.0)
    assert (b5.lon_west, b5.lon_east) == (95.0, 100.0)
    assert (b5.lat_center, b5.lon_center) == (-27.5, 97.5)

    b1 = decode_cwp_grid("5225095")
    assert b1.grid_deg == 1.0
    assert (b1.lat_south, b1.lat_north) == (-26.0, -25.0)
    assert (b1.lon_west, b1.lon_east) == (95.0, 96.0)
    # 1x1 cell must map to the exact same canonical 5x5 parent cell as 6225095
    assert latlon_to_cell_index(b1.lat_center, b1.lon_center) == latlon_to_cell_index(
        b5.lat_center, b5.lon_center
    )

    bne = decode_cwp_grid("6105080")
    assert (bne.lat_south, bne.lat_north) == (5.0, 10.0)
    assert (bne.lon_west, bne.lon_east) == (80.0, 85.0)

    with pytest.raises(ValueError):
        decode_cwp_grid("999")
    with pytest.raises(ValueError):
        decode_cwp_grid("1225095")
    # Regression test: historical IOTC rows can carry CWP size digit 2 (e.g. '2120060')
    with pytest.raises(ValueError):
        decode_cwp_grid("2120060")


def test_spherical_cell_area_monotone() -> None:
    """5x5 spherical cell area shrinks monotonically with |lat|."""
    a_eq = cell_area_km2(-5.0, 0.0, 5.0)
    a_30 = cell_area_km2(-35.0, -30.0, 5.0)
    assert 300_000.0 < a_eq < 312_000.0
    assert 240_000.0 < a_30 < 270_000.0
    assert a_30 < a_eq
    areas = grid_cell_areas_km2()
    assert areas.shape == (N_CELLS,)
    assert np.all(areas > 0.0)


def test_model_a_zero_effort_and_linearity() -> None:
    """Model A gives lambda=0, BF=1 at zero effort and scales linearly with effort."""
    plume = _dummy_plume(5)
    wind = np.full((4, N_CELLS), 7.0)
    z = np.zeros((4, N_CELLS))
    eg0 = EffortGrid(2014, TARGET_MONTHS, z, z, z, 0)
    r0 = run_model_a(plume, eg0, wind)
    assert np.allclose(r0.expected_sightings, 0.0)
    assert r0.bf_max_over_min == pytest.approx(1.0)

    h1 = np.full((4, N_CELLS), 50_000.0)
    eg1 = EffortGrid(2014, TARGET_MONTHS, h1, z, z, N_CELLS)
    eg2 = EffortGrid(2014, TARGET_MONTHS, 2.0 * h1, z, z, N_CELLS)
    r1 = run_model_a(plume, eg1, wind)
    r2 = run_model_a(plume, eg2, wind)
    assert np.allclose(r2.expected_sightings, 2.0 * r1.expected_sightings)


def test_model_b_overdispersion_heavier_tail_than_poisson() -> None:
    """Negative binomial / marginalized Model B has heavier zero-sighting tail than fixed Poisson."""
    plume = _dummy_plume(5)
    wind = np.full((4, N_CELLS), 6.0)
    z = np.zeros((4, N_CELLS))
    h = np.full((4, N_CELLS), 5_000_000.0)
    eg = EffortGrid(2014, TARGET_MONTHS, h, z, z, N_CELLS)
    rb = run_model_b([plume], eg, wind, n_draws=128, seed=42)
    # For every latitude, marginalized P(0) must exceed exp(-median_lambda) due to Jensen + NegBin
    assert np.all(rb.marginal_p_zero > np.exp(-rb.lambda_median))
    assert np.all((rb.marginal_p_zero > 0.0) & (rb.marginal_p_zero <= 1.0))


def test_model_c_sar_bound_caps_lambda() -> None:
    """Model C enforces lambda_SAR <= 3.0 upper bound on detectability."""
    plume = _dummy_plume(5)
    wind = np.full((4, N_CELLS), 8.0)
    z = np.zeros((4, N_CELLS))
    h = np.full((4, N_CELLS), 100_000.0)
    eg = EffortGrid(2014, TARGET_MONTHS, h, z, z, N_CELLS)
    ra = run_model_a(plume, eg, wind)
    rc = run_model_c(plume, eg, wind, ra)
    # Since Model A uses N_0=300 whereas SAR bound caps N_0 around ~7.2, Model C lambda << Model A
    assert rc.implied_sar_lambda_under_model_a > 50.0
    assert np.all(rc.sar_calibrated_lambda_upper < ra.expected_sightings)


def test_sea_state_visibility_bounds() -> None:
    w = np.array([0.0, 5.0, 10.0, 15.0])
    v = sea_state_visibility(w, gamma_wind=8.0)
    assert v[0] == pytest.approx(1.0)
    assert v[1] == pytest.approx(1.0)
    assert v[2] < v[1]
    assert v[3] < v[2]


def test_blinding_guard_blocks_2014_in_nulls() -> None:
    """Pre-unblinding null suite MUST raise ValueError if 2014 data is passed."""
    plume = _dummy_plume(3)
    z = np.zeros((4, N_CELLS))
    eg2014 = EffortGrid(2014, TARGET_MONTHS, z, z, z, 0)
    from src.data_io import OceanWindFields

    dummy_fields = OceanWindFields(
        soda_lat=np.array([-50.0, 0.0]),
        soda_lon=np.array([20.0, 125.0]),
        soda_u=np.zeros((4, 2, 2)),
        soda_v=np.zeros((4, 2, 2)),
        ascat_lat=np.array([-50.0, 0.0]),
        ascat_lon=np.array([20.0, 125.0]),
        ascat_u=np.zeros((4, 2, 2)),
        ascat_v=np.zeros((4, 2, 2)),
        gdp_lat=np.array([-50.0, 0.0]),
        gdp_lon=np.array([20.0, 125.0]),
        gdp_up2=np.zeros((2, 2)),
        gdp_vp2=np.zeros((2, 2)),
        cell_wind_speed=np.full((4, N_CELLS), 8.0),
        ocean_mask=np.ones(N_CELLS, dtype=bool),
    )
    with pytest.raises(ValueError, match="BLINDING VIOLATION"):
        run_pre_unblinding_nulls(plume, [plume], dummy_fields, {2014: eg2014})
