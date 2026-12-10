"""
Dynamics (`flyft.dynamics`)
===========================

.. currentmodule:: flyft.dynamics

Models and solvers for dynamic density functional theory.

Fluxes
------

flux models are also a key component of the DDFT framework. Mobility tensor
define how particles move in response to gradients in chemical potential and
external forces. The ``flyft`` package provides several built-in flux models for
hard-sphere fluids. These include:

.. autosummary::
    :toctree: generated/

    Flux
    CompositeFlux
    BrownianDiffusiveFlux
    RPYDiffusiveFlux

Time integrators
----------------

.. autosummary::
    :toctree: generated/

    Integrator
    ExplicitEulerIntegrator
    ImplicitEulerIntegrator
    CrankNicolsonIntegrator

"""

from . import _flyft, mirror
from .mixins import CompositeMixin, FixedPointAlgorithmMixin
from .state import Fields


class Flux(mirror.Mirror, mirrorclass=_flyft.Flux):
    """Base object for flux.

    The flux is defined as the amount per area per time through the *lower* edge
    of the mesh volume.

    """

    def __init__(self):
        super().__init__()

    _compute = mirror.Method(mirrorname="compute")

    def compute(self, grand, state):
        r"""Calculate flux.

        Parameters
        ----------
        grand: GrandPotential
            Grand potential
        state: State
            State.
        """
        self._compute(grand, state)

    fluxes = mirror.WrappedProperty(Fields, """dict[str, Field]: Flux per type.""")


class CompositeFlux(Flux, CompositeMixin, mirrorclass=_flyft.CompositeFlux):
    r"""Composite flux combining multiple flux components.

    `CompositeFlux` allows combining multiple flux objects into a single
    flux calculation.

    Parameters
    ----------
    objects : list, optional
        List of flux objects to combine. Can be set later using the `objects`
        attribute.

    Example
    -------
    Create a composite flux from multiple components:

    .. code-block:: python

        diffusive_flux_1 = flyft.dynamics.BrownianDiffusiveFlux()
        diffusive_flux_2 = flyft.dynamics.BrownianDiffusiveFlux()
        composite = flyft.dynamics.CompositeFlux([diffusive_flux_1, diffusive_flux_2])

    """

    def __init__(self, objects=None):
        super().__init__()
        if objects is not None:
            self.objects = objects


class BrownianDiffusiveFlux(Flux, mirrorclass=_flyft.BrownianDiffusiveFlux):
    r"""Brownian diffusive flux for particle transport.

    Computes particle flux with free-draining hydrodynamics. The flux is given by:

    .. math::

        \mathbf{j} = -D\rho(\mathbf{r}, t) \nabla_{\mathbf{r}}
        \frac{\delta\mathcal{F}}{\delta \rho(\mathbf{r}, t)}

    where :math:`D` is the diffusivity, :math:`\rho` is the density, and
    :math:`\mathcal{F}` is the free-energy functional represented by the grand
    potential.

    Example
    -------
    Create a Brownian diffusive flux and set diffusivities:

    .. code-block:: python

        flux = flyft.dynamics.BrownianDiffusiveFlux()
        flux.diffusivities['A'] = 1.0
        flux.diffusivities['B'] = 0.5

    """

    def __init__(self):
        super().__init__()

    diffusivities = mirror.WrappedProperty(
        mirror.MutableMapping,
        r"""dict[str, float]: Diffusion coefficient :math:`D` per type.""",
    )


class RPYDiffusiveFlux(Flux, mirrorclass=_flyft.RPYDiffusiveFlux):
    r"""Rotne-Prager-Yamakawa (RPY) diffusive flux with hydrodynamic
    interactions.

    Computes particle flux including hydrodynamic interactions between particles
    using the Rotne-Prager-Yamakawa mobility tensor for hard spheres. The flux
    is given by:

    .. math::

        \mathbf{j}(\mathbf{x}) = - \int d\mathbf{y} \rho^{(2)}(\mathbf{x},\mathbf{y})
        \,{\mathbf{M}}^{(2)} (\mathbf{x}-\mathbf{y})\cdot\nabla_{\mathbf{y}}
        \frac{\delta \mathcal{F}}{\delta\rho(\mathbf{y})}

    where :math:`\rho` is the density, :math:`\rho^{(2)}` is the two-particle
    density correlation function **approximated as dilute hard spheres**,
    :math:`\mathbf{M}^{(2)}` is the RPY mobility tensor, and :math:`\mathcal{F}`
    is the free-energy functional represented by the grand potential.

    .. note::

        This flux currently only works with a `SphericalMesh` due to simplifications
        used to evaluate the integral.

    Example
    -------
    Create an RPY diffusive flux and set parameters:

    .. code-block:: python

        flux = flyft.dynamics.RPYDiffusiveFlux()
        flux.diameters['A'] = 1.0
        flux.diameters['B'] = 2.0
        flux.viscosity = 1.0

    """

    def __init__(self):
        super().__init__()

    diameters = mirror.WrappedProperty(
        mirror.MutableMapping, """dict[str, float]: Sphere diameter per type."""
    )
    viscosity = mirror.Property("""dict[str, float]: Fluid viscosity.""")


class Integrator(mirror.Mirror, mirrorclass=_flyft.Integrator):
    r"""Base class for time integration of density fields.

    An `Integrator` advances the system state in time by applying fluxes
    computed from the grand potential and current state. It supports both
    fixed and adaptive timestep schemes for stability and efficiency.

    All integrator classes must implement specific integration schemes
    (explicit, implicit, etc.) while sharing common functionality for
    timestep management and adaptive stepping.

    """

    timestep = mirror.Property("""float: Integration timestep.""")
    adaptive = mirror.Property("""bool: If True, use adaptive timestep control.""")
    adapt_delay = mirror.Property(
        """float: Time delay before starting adaptive timestep control."""
    )
    adapt_tolerance = mirror.Property(
        """float: Error tolerance for adaptive timestep control."""
    )
    adapt_minimum = mirror.Property(
        """float: Minimum allowed timestep for adaptive control."""
    )

    _advance = mirror.Method(mirrorname="advance")

    def advance(self, flux, grand, state, time):
        r"""Solve dynamic density functional theory conservation laws.

        Parameters
        ----------
        flux: Flux
            Flux acting on particles.
        grand: GrandPotential
            Grand potential.
        state: State
            State to advance.
        time: float
            Amount of time to advance (may be negative).

        """
        return self._advance

    def use_adaptive(self, delay=0, tolerance=1.0e-8, minimum=1.0e-8):
        """Enable adaptive timestep control.

        Configures the integrator to use adaptive timestep control based on
        error estimation. The timestep is automatically adjusted to maintain
        the specified error tolerance.

        Parameters
        ----------
        delay : float, optional
            Time delay before adaptive control begins. Default is 0.
        tolerance : float, optional
            Error tolerance for timestep adjustment. Default is 1e-8.
        minimum : float, optional
            Minimum allowed timestep. Default is 1e-8.

        Example
        -------
        Enable adaptive timestep control:

        .. code-block:: python

            integrator.use_adaptive(delay=10.0, tolerance=1e-6, minimum=1e-10)

        """
        self.adaptive = True
        self.adapt_delay = delay
        self.adapt_tolerance = tolerance
        self.adapt_minimum = minimum


class CrankNicolsonIntegrator(
    Integrator, FixedPointAlgorithmMixin, mirrorclass=_flyft.CrankNicolsonIntegrator
):
    r"""Crank-Nicolson time integrator with second-order accuracy.

    Implements the Crank-Nicolson scheme, which is second-order accurate in time
    and unconditionally stable. The scheme uses an implicit trapezoidal rule
    that averages the flux at the current and next timesteps:

    .. math::

        \rho^{n+1} = \rho^n + \frac{\Delta t}{2} \left( F[\rho^n] +
                                                        F[\rho^{n+1}] \right)

    where :math:`F[\\rho]` represents the flux evaluation. Since this is an
    implicit method, it requires iterative solution at each timestep.

    Parameters
    ----------
    timestep : float
        Integration timestep.
    mix_parameter : float
        Mixing parameter for fixed-point iteration convergence.
    max_iterations : int
        Maximum number of iterations for implicit solve.
    tolerance : float
        Convergence tolerance for implicit solve.

    Example
    -------
    Create a Crank-Nicolson integrator:

    .. code-block:: python

        integrator = flyft.dynamics.CrankNicolsonIntegrator(
            timestep=0.01,
            mix_parameter=0.1,
            max_iterations=100,
            tolerance=1e-8
        )

    """

    def __init__(self, timestep, mix_parameter, max_iterations, tolerance):
        super().__init__(timestep, mix_parameter, max_iterations, tolerance)


class ExplicitEulerIntegrator(Integrator, mirrorclass=_flyft.ExplicitEulerIntegrator):
    r"""Explicit Euler time integrator with first-order accuracy.

    Implements the explicit (forward) Euler method, which is first-order
    accurate in time and conditionally stable. The scheme uses the current
    flux to advance the density:

    .. math::
        \rho^{n+1} = \rho^n + \Delta t \, F[\rho^n]

    where :math:`F[\rho]` represents the flux evaluation. This explicit
    method is simple and efficient but requires small timesteps for stability.

    Parameters
    ----------
    timestep : float
        Integration timestep. Must be sufficiently small for stability.

    Example
    -------
    Create an explicit Euler integrator:

    .. code-block:: python

        integrator = flyft.dynamics.ExplicitEulerIntegrator(timestep=0.001)

    """

    def __init__(self, timestep):
        super().__init__(timestep)


class ImplicitEulerIntegrator(
    Integrator, FixedPointAlgorithmMixin, mirrorclass=_flyft.ImplicitEulerIntegrator
):
    r"""Implicit Euler time integrator with first-order accuracy.

    Implements the implicit (backward) Euler method, which is first-order
    accurate in time and unconditionally stable. The scheme uses the flux
    at the next timestep to advance the density:

    .. math::
        \rho^{n+1} = \rho^n + \Delta t \, F[\rho^{n+1}]

    where :math:`F[\rho]` represents the flux evaluation. Since this is an
    implicit method, it requires iterative solution at each timestep but
    offers superior stability compared to explicit methods.

    Parameters
    ----------
    timestep : float
        Integration timestep.
    mix_parameter : float
        Mixing parameter for fixed-point iteration convergence.
    max_iterations : int
        Maximum number of iterations for implicit solve.
    tolerance : float
        Convergence tolerance for implicit solve.

    Example
    -------
    Create an implicit Euler integrator:

    .. code-block:: python

        integrator = flyft.dynamics.ImplicitEulerIntegrator(
            timestep=0.1,
            mix_parameter=0.1,
            max_iterations=100,
            tolerance=1e-8
        )

    .. note::

        The implicit Euler method is unconditionally stable, allowing larger
        timesteps than explicit methods. However, it requires solving a nonlinear
        system at each timestep, which can be computationally expensive.

    """

    def __init__(self, timestep, mix_parameter, max_iterations, tolerance):
        super().__init__(timestep, mix_parameter, max_iterations, tolerance)
