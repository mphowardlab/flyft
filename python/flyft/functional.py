"""
Functionals (`flyft.functional`)
================================

.. currentmodule:: flyft.functional

The free-energy functional is the core of a classical density functional theory.
It represents the intrinsic thermodynamics of the fluid.

.. autosummary::
    :toctree: generated/

    Functional

Free-energy functionals are typically broken into three components: ideal, excess,
and external. In `flyft`, the `GrandPotential` combines these components together.

.. autosummary::
    :toctree: generated/

    GrandPotential

The ideal functional is typically that of the ideal-gas mixture:

.. autosummary::
    :toctree: generated/

    IdealGas

Intermolecular interactions are added through the excess free-energy functional,
relative to the ideal free-energy functional. The excess functional is typically
an approximation, so there are different ways to represent it. One class of
excess functional uses only the *local* density to estimate the excess free
energy density. The following local-density functionals are available in
`flyft`:

.. autosummary::
    :toctree: generated/

    VirialExpansion
    BoublikHardSphere

Another class of excess functional uses a *nonlocal* (or *weighted*) density
to estimate the excess free-energy density. These functionals are typically
required, for example, to capture inhomogeneities in confinement.
The following nonlocal-density functionals, all based on fundamental measure
theory, are available in `flyft`:

.. autosummary::
    :toctree: generated/

    RosenfeldFMT
    WhiteBear
    WhiteBearMarkII

Multiple functionals can be combined together:

.. autosummary::
    :toctree: generated/

    CompositeFunctional

See `flyft.external` for a list of external potentials that can be imposed.

"""

from . import _flyft, mirror
from .mixins import CompositeMixin
from .state import Fields


class Functional(mirror.Mirror, mirrorclass=_flyft.Functional):
    r"""Base class for free energy functionals.

    `Functional` computes the free energy contribution and its functional
    derivatives with respect to the density fields.

    All functionals implement the `compute` method to evaluate both the total
    free energy value and the derivatives (chemical potential contributions)
    for all particle types in the system.
    """

    def __init__(self):
        super().__init__()

    derivatives = mirror.WrappedProperty(
        Fields, """Fields: Functional derivative for each particle type."""
    )
    value = mirror.Property("""float: Total free energy.""")

    _compute = mirror.Method(mirrorname="compute")

    def compute(self, state, value=True):
        """Compute the functional and its derivatives.

        Parameters
        ----------
        state : State
            System state containing density fields and mesh information.
        value : bool, optional
            Whether to compute the total free energy value. Default is True.
        """
        self._compute(state, value)


class BoublikHardSphere(Functional, mirrorclass=_flyft.BoublikHardSphereFunctional):
    r"""BMCSL hard-sphere excess free-energy functional.

    Implements the BMCSL equation of state for hard sphere mixtures using
    local density approximations (LDA).

    Example
    -------
    Apply BMCSL hard sphere free-energy functional:

    .. code-block:: python

        functional = flyft.functional.BoublikHardSphere()
        functional.diameters['A'] = 1.0
        functional.diameters['B'] = 1.5

    """

    def __init__(self):
        super().__init__()

    diameters = mirror.WrappedProperty(
        mirror.MutableMapping,
        """dict[str, float]: Hard sphere diameter for each type.""",
    )


class CompositeFunctional(
    Functional, CompositeMixin, mirrorclass=_flyft.CompositeFunctional
):
    r"""Composite functional.

    `CompositeFunctional` allows multiple functional objects to be combined
    into a single object.

    The total free energy is the sum of all component functionals, and
    derivatives are computed by summing the individual contributions.

    Parameters
    ----------
    objects : list, optional
        List of functional objects to combine. Can be set later using
        the `objects` attribute.

    Example
    -------
    Create a composite functional from multiple components:

    .. code-block:: python

        ideal = flyft.functional.IdealGas()
        hard_sphere = flyft.functional.WhiteBear()
        composite = flyft.CompositeFunctional([ideal, hard_sphere])

    """

    def __init__(self, objects=None):
        super().__init__()
        if objects is not None:
            self.objects = objects


class GrandPotential(Functional, mirrorclass=_flyft.GrandPotential):
    r"""Grand potential functional.

    The `GrandPotential` combines ideal gas, excess, and external potential
    contributions to form the total functional:

    .. math::
        \Omega[\rho] = F_{\text{ideal}}[\rho] + F_{\text{excess}}[\\rho]
                        + \int V_{\text{ext}}(\mathbf{r})
                        \rho(\mathbf{r}) d\mathbf{r}

    where :math:`F_{\text{ideal}}` is the ideal gas contribution,
    :math:`F_{\text{excess}}` represents particle interactions, and
    :math:`V_{\text{ext}}` is the external potential.

    Additionally, two types of `constraints` may be imposed on each particle
    type:

    * Constant number.
    * Constant chemical potential.

    If a constant chemical potential is imposed, an additional term is added to
    the functional. The constant number constraint does not modify the functional
    but may be used by other solvers.

    Parameters
    ----------
    ideal : IdealGas, optional
        Ideal gas functional component.
    excess : Functional, optional
        Excess free energy functional for particle interactions.
    external : ExternalPotential, optional
        External potential component.

    Example
    -------
    Create a grand potential functional:

    .. code-block:: python

        ideal = flyft.functional.IdealGas()
        excess = flyft.functional.WhiteBear()
        external = flyft.external.HardWall(origin=0.0, normal=1.0)
        grand = flyft.functional.GrandPotential(ideal=ideal, excess=excess,
                                                external=external)

    """

    def __init__(self, ideal=None, excess=None, external=None):
        super().__init__()
        if ideal is not None:
            self.ideal = ideal
        if excess is not None:
            self.excess = excess
        if external is not None:
            self.external = external

    Constraint = _flyft.GrandPotential.Constraint
    """Thermodynamic constraint on particle type.

    Attributes
    ----------
    N
        Constant number.
    mu
        Constant chemical potential.

    """

    def constrain(self, key, value, constraint_type):
        """Apply a constraint to a particle type.

        Parameters
        ----------
        key : str
            Particle type name.
        value : float
            Constraint value.
        constraint_type : Constraint
            Type of constraint to apply.
        """
        self.constraints[key] = value
        self.constraint_types[key] = constraint_type

    ideal = mirror.Property("""IdealGas: Ideal contribution.""")
    excess = mirror.Property("""Functional: Excess contribution.""")
    external = mirror.Property("""ExternalPotential: External potential.""")
    constraints = mirror.WrappedProperty(
        mirror.MutableMapping,
        """dict[str, float]: Constraints for each particle type.""",
    )
    constraint_types = mirror.WrappedProperty(
        mirror.MutableMapping,
        """dict[str, Constraint]: Type of constraint for each particle type.""",
    )


class IdealGas(Functional, mirrorclass=_flyft.IdealGasFunctional):
    r"""Ideal gas functional for non-interacting particles.

    Implements the ideal gas free energy functional:

    .. math::

        \mathcal{F}_{\mathrm{ideal}}[\rho] = k_B T \int \rho(\mathbf{r}) \left[
                                \ln(\rho(\mathbf{r}) v) - 1 \right]
                                d\mathbf{r}

    where :math:`\rho(\mathbf{r})` is the density field, :math:`v` is the
    molecular volume, :math:`k_B` is Boltzmann's constant, and :math:`T`
    is temperature.

    This functional provides the entropic contribution for non-interacting
    particles and is typically combined with excess functionals to describe
    interacting systems.

    Example
    -------
    Create an ideal gas functional:

    .. code-block:: python

        ideal = flyft.functional.IdealGas()
        ideal.volumes['A'] = 1.0
        ideal.volumes['B'] = 1.5

    """

    def __init__(self):
        super().__init__()

    volumes = mirror.WrappedProperty(
        mirror.MutableMapping, """dict[str, float]: Molecular volume per type"""
    )


class RosenfeldFMT(Functional, mirrorclass=_flyft.RosenfeldFMT):
    r"""Rosenfeld fundamental measure theory functional for hard spheres.

    Implements the original Rosenfeld fundamental measure theory (FMT)
    functional for hard sphere systems. This functional provides an
    accurate description of hard sphere correlations and excluded volume
    effects using weighted densities based on fundamental measures.

    Example
    -------
    Create a Rosenfeld FMT functional:

    .. code-block:: python

        fmt = flyft.functional.RosenfeldFMT()
        fmt.diameters['A'] = 1.0
        fmt.diameters['B'] = 1.2

    """

    def __init__(self):
        super().__init__()

    diameters = mirror.WrappedProperty(
        mirror.MutableMapping,
        """dict[str, float]: Hard sphere diameter for each type.""",
    )


class VirialExpansion(Functional, mirrorclass=_flyft.VirialExpansion):
    r"""Virial expansion functional for weakly interacting systems.

    Implements a virial expansion functional that approximates the excess
    free energy using second-order virial coefficients.

    Example
    -------
    Create a virial expansion functional:

    .. code-block:: python

        virial = flyft.functional.VirialExpansion()
        virial.coefficients[('A', 'A')] = -0.5  # Second virial coefficient
        virial.coefficients[('A', 'B')] = -0.3

    """

    def __init__(self):
        super().__init__()

    coefficients = mirror.WrappedProperty(
        mirror.MutableMapping,
        (
            """dict[tuple[str, str], float]: """
            + """Second virial coefficient per pair of types."""
        ),
    )


class WhiteBear(RosenfeldFMT, mirrorclass=_flyft.WhiteBear):
    """White Bear fundamental measure theory functional for hard spheres.

    Implements the White Bear version of fundamental measure theory (FMT),
    which is an variation of the Rosenfeld FMT functional.

    Example
    -------
    Create a White Bear FMT functional:

    .. code-block:: python

        fmt = flyft.functional.WhiteBear()
        fmt.diameters['A'] = 1.0
        fmt.diameters['B'] = 1.2

    """

    def __init__(self):
        super().__init__()


class WhiteBearMarkII(WhiteBear, mirrorclass=_flyft.WhiteBearMarkII):
    """White Bear Mark II fundamental measure theory functional for hard spheres.

    Implements the White Bear Mark II version of fundamental measure theory,
    which is another variation of the White Bear functional.

    Example
    -------
    Create a White Bear Mark II FMT functional:

    .. code-block:: python

        fmt = flyft.functional.WhiteBearMarkII()
        fmt.diameters['A'] = 1.0
        fmt.diameters['B'] = 1.2

    """

    def __init__(self):
        super().__init__()
