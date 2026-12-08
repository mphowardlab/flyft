"""
External potentials (`flyft.external`)
======================================

.. currentmodule:: flyft.external

External potentials are typically used to impose a field or confining geometry
on a fluid. Since confinement is a common use case, `flyft` implements a
base functional for creating a `WallPotential` from its origin and normal
vector.

.. autosummary::
    :nosignatures:
    :toctree: generated/

    ExternalPotential
    CompositeExternalPotential
    WallPotential

The following external fields are implemented in `flyft`:

.. autosummary::
    :nosignatures:
    :toctree: generated/

        LinearPotential

The following wall potentials are implemented in `flyft`:

.. autosummary::
    :nosignatures:
    :toctree: generated/

    ExponentialWall
    HardWall
    HarmonicWall
    LennardJones93Wall

"""

from . import _flyft, mirror
from .functional import Functional
from .mixins import CompositeMixin


class ExternalPotential(Functional, mirrorclass=_flyft.ExternalPotential):
    """Base class for external potential.

    This object represents the type of functional for an external potential.
    It should not be instantiated directly.

    """

    pass


class CompositeExternalPotential(
    ExternalPotential, CompositeMixin, mirrorclass=_flyft.CompositeExternalPotential
):
    r"""Multiple external potentials.

    This potential combines multiple `ExternalPotential` objects into one
    effective external potential that can be attached to a `GrandPotential`.

    Parameters
    ----------
    objects : list of `ExternalPotential`, optional
        List of external potentials to combine.

    """

    def __init__(self, objects=None):
        super().__init__()
        if objects is not None:
            self.objects = objects


class LinearPotential(ExternalPotential, mirrorclass=_flyft.LinearPotential):
    r"""Linear field."""

    def set_line(self, type_, x, y, slope):
        self.xs[type_] = x
        self.ys[type_] = y
        self.slopes[type_] = slope

    xs = mirror.WrappedProperty(mirror.MutableMapping)
    ys = mirror.WrappedProperty(mirror.MutableMapping)
    slopes = mirror.WrappedProperty(mirror.MutableMapping)


class WallPotential(ExternalPotential):
    """Field imposed by a planar wall.

    Parameters
    ----------
    origin: float
        Position of wall.
    normal: float
        Direction from wall that points into the fluid. Should typically be
        1 or -1, but will be normalized if necessary.

    """

    def __init__(self, origin, normal):
        super().__init__(origin, normal)
        # force a second time to cache if needed
        self.origin = origin
        self.normal = normal

    origin = mirror.Property()
    normal = mirror.Property()


class ExponentialWall(WallPotential, mirrorclass=_flyft.ExponentialWallPotential):
    """Exponential field from a wall."""

    epsilons = mirror.WrappedProperty(mirror.MutableMapping)
    kappas = mirror.WrappedProperty(mirror.MutableMapping)
    shifts = mirror.WrappedProperty(mirror.MutableMapping)


class HardWall(WallPotential, mirrorclass=_flyft.HardWallPotential):
    """Hard wall."""

    diameters = mirror.WrappedProperty(mirror.MutableMapping)


class HarmonicWall(WallPotential, mirrorclass=_flyft.HarmonicWallPotential):
    """Harmonic repulsion."""

    spring_constants = mirror.WrappedProperty(mirror.MutableMapping)
    shifts = mirror.WrappedProperty(mirror.MutableMapping)


class LennardJones93Wall(WallPotential, mirrorclass=_flyft.LennardJones93WallPotential):
    """Lennards-Jones 9-3 interaction."""

    epsilons = mirror.WrappedProperty(mirror.MutableMapping)
    sigmas = mirror.WrappedProperty(mirror.MutableMapping)
    cutoffs = mirror.WrappedProperty(mirror.MutableMapping)
    shifts = mirror.WrappedProperty(mirror.MutableMapping)
