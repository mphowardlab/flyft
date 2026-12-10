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
    r"""Linear field.

    .. math::

        V(x) = y_0 + m (x-x_0)

    where :math:`(x_0,y_0)` is a point on the line and :math:`m` is it slope.

    """

    def set_line(self, type_, x, y, slope):
        """Convenience method to set all parameters for a given type.

        Parameters
        ----------
        type_: str
            Type to assign parameters for.
        x: float
            Position :math:`x_0` of point on line.
        y: float
            Value :math:`y_0` of line at :math:`x_0`.
        slope: float
            Slope :math:`m` of line.

        """
        self.xs[type_] = x
        self.ys[type_] = y
        self.slopes[type_] = slope

    xs = mirror.WrappedProperty(
        mirror.MutableMapping,
        r"""dict[str, float]: position :math:`x_0` of point on line.""",
    )
    ys = mirror.WrappedProperty(
        mirror.MutableMapping,
        r"""dict[str, float]: value :math:`y_0` of line at :math:`x_0`.""",
    )
    slopes = mirror.WrappedProperty(
        mirror.MutableMapping, r"""dict[str, float]: slope :math:`m` of line."""
    )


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

    origin = mirror.Property("""float: Position of wall.""")
    normal = mirror.Property("""float: Normal direction (1 or -1).""")


class ExponentialWall(WallPotential, mirrorclass=_flyft.ExponentialWallPotential):
    r"""Yukawa-style wall.

    .. math::

        V(\Delta x) = \varepsilon e^{-\kappa \Delta x}

    where :math:`\varepsilon` is the energy parameter and :math:`\kappa` is the
    inverse length parameter in the usual Yukawa sense and :math:`\Delta x` is the
    distance of the particle normal to the wall. This distance depends on
    the `origin` and `normal`, with the `origin` optionally shifted per type by
    `shifts`.

    """

    epsilons = mirror.WrappedProperty(
        mirror.MutableMapping,
        r"""dict[str, float]: Energy parameter :math:`\varepsilon` per type.""",
    )
    kappas = mirror.WrappedProperty(
        mirror.MutableMapping,
        r"""dict[str, float]: Inverse length scale :math:`\kappa` per type.""",
    )
    shifts = mirror.WrappedProperty(
        mirror.MutableMapping, r"""dict[str, float]: Shift distance per type."""
    )


class HardWall(WallPotential, mirrorclass=_flyft.HardWallPotential):
    r"""Hard wall.

    .. math::

        V(\Delta x) = +\infty, \quad \Delta x < d/2

    where :math:`d` is the hard-sphere diameter and :math:`\Delta x` is the
    distance of the particle center normal to the wall. This distance depends on
    the `origin` and `normal`. This potential hence excludes particles from the
    wall, and it is zero when :math:`\Delta x \ge 0`.

    .. warning::

        Because this potential is discontinuous, there can be discretization
        artifacts that must be handled carefully.

    """

    diameters = mirror.WrappedProperty(
        mirror.MutableMapping, """dict[str, float]: Hard-sphere diameter per type."""
    )


class HarmonicWall(WallPotential, mirrorclass=_flyft.HarmonicWallPotential):
    r"""Harmonic repulsion.

    .. math::

        V(\Delta x) = \frac{k}{2} \Delta x^2, \quad \Delta x < 0

    where :math:`k` is the spring constant and :math:`\Delta x` is the distance normal
    to the wall. This distance depends on the `origin` and `normal`, with the
    `origin` optionally shifted per type by `shifts`. This potential hence softly
    repels particles from the wall. It is zero when :math:`\Delta x \ge 0`.

    """

    spring_constants = mirror.WrappedProperty(
        mirror.MutableMapping,
        """dict[str, float]: Spring constant :math:`k` per type.""",
    )
    shifts = mirror.WrappedProperty(
        mirror.MutableMapping, """dict[str, float]: Shift distance per type."""
    )


class LennardJones93Wall(WallPotential, mirrorclass=_flyft.LennardJones93WallPotential):
    r"""Lennards-Jones 9-3 interaction.

    .. math::

        V(\Delta x) = \varepsilon
            \left[\frac{2}{15}\left(\frac{\sigma}{\Delta x}\right)^9 -
                \left(\frac{\sigma}{\Delta x}\right)^3 \right],
            \quad \Delta x < x_{\rm c}

    where :math:`\varepsilon` is the energy parameter and :math:`\sigma` is the
    length parameter in the usual Lennard-Jones sense, and :math:`\Delta x` is the
    distance normal to the wall. This energy function optionally may be shifted to
    zero at the cutoff :math:`x_{\rm c}`. It is always zero for
    :math:`\Delta x \ge x_{\rm c}`.

    """

    epsilons = mirror.WrappedProperty(
        mirror.MutableMapping,
        r"""dict[str, float]: Energy parameter :math:`\varepsilon` per type.""",
    )
    sigmas = mirror.WrappedProperty(
        mirror.MutableMapping,
        r"""dict[str, float]: Length parameter :math:`\sigma` per type.""",
    )
    cutoffs = mirror.WrappedProperty(
        mirror.MutableMapping,
        r"""dict[str, float]: Cutoff distance :math:`x_{\rm c}` per type.""",
    )
    shifts = mirror.WrappedProperty(
        mirror.MutableMapping,
        r"""dict[str, bool]: Whether to shift energy to zero at `cutoffs` per type.""",
    )
