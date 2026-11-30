"""Reject invalid geometry and heat-sink parameters before solving."""
from types import SimpleNamespace

import numpy as np
import pytest

from models.heat_exchanger.secondary_side import FixedTemperatureWaterSink
from models.piping import Piping
from models.vessel import Vessel
from system.builder import load_inputs


@pytest.mark.parametrize("faces", [[0, 2, 1], [0, np.nan, 2], [0, 1, np.inf], [0, 0, 2]])
def test_vertical_cells_reject_folded_or_nonfinite_grid(faces):
    with pytest.raises(ValueError, match="monotone"):
        Piping({"flow_area_m2": 1.0, "hydraulic_diameter_m": 0.1, "z_faces_m": faces},
               initial={"m_dot": 1.0, "T": 500.0, "p": 1e5})
    with pytest.raises(ValueError, match="monotone"):
        Vessel({"inner_diameter_m": 2, "outer_diameter_m": 3}, z_faces=faces, initial={"T": 500.0})


@pytest.mark.parametrize("U", [-1.0, 0.0, np.nan, np.inf])
def test_sg_rejects_nonphysical_conductance(U):
    cfg = load_inputs().operation["boundaries"]["sg_heat_sink"]
    with pytest.raises(ValueError, match="U must be positive"):
        FixedTemperatureWaterSink(cfg, helium_side=SimpleNamespace(), U=U)
