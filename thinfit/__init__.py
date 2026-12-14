"""thinfit: physics-constrained metaheuristic fitting for thin-film characterization."""
from .xrd import XRDModel
from .absorption import AbsorptionEdgeModel, tauc_urbach_alpha, classic_tauc, classic_urbach
from .optimizers import run, ALGORITHMS, stream_seeds
from . import synth, metrics

__all__ = ["XRDModel", "AbsorptionEdgeModel", "tauc_urbach_alpha", "classic_tauc", "stream_seeds",
           "classic_urbach", "run", "ALGORITHMS", "synth", "metrics"]
