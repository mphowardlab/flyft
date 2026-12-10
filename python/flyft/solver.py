"""
Solvers (`flyft.solver`)
========================

.. currentmodule:: flyft.solver

Solvers for equilibrium classical density functional theory.

.. autosummary::
    :toctree: generated/

    Solver
    PicardIteration

"""

from . import _flyft, mirror


class Solver(mirror.Mirror, mirrorclass=_flyft.Solver):
    r"""Base class for iterative solvers in density functional theory.

    `Solver` implements iterative algorithms to find equilibrium density
    distributions by minimizing the grand potential functional. The solver
    iteratively updates density fields until convergence is achieved.

    All solver classes implement the `solve` method to perform the iterative
    procedure and find the equilibrium solution.

    """

    def __init__(self):
        super().__init__()

    _solve = mirror.Method(mirrorname="solve")

    def solve(self, grand, state):
        r"""Solve for equilibrium density profiles.

        Parameters
        ----------
        grand: GrandPotential
            Grand potential to solve profiles for.
        state: State
            State to solve profiles for.

        Returns
        -------
        bool
            True if solver successfully converged.

        """
        return self._solve(grand, state)


class PicardIteration(Solver, mirrorclass=_flyft.PicardIteration):
    r"""Picard iteration solver for equilibrium DFT calculations.

    Implements Picard iteration method (also known as fixed-point iteration)
    to solve the equilibrium condition in density functional theory:

    .. math::

        \rho_i^{j+1}(\mathbf{r}) = (1-\alpha) \rho_i^{j}(\mathbf{r})
                                        + \alpha \rho_i^{j}(\mathbf{r})

    where :math:`\alpha` is the mixing parameter,
    :math:`\rho_i^{j+1}(\mathbf{r})` is the new density field
    value, and :math:`\rho_i^{j}(\mathbf{r})` is the current estimate of the
    density field which is given by:

    .. math::

        \rho_i^{j}(\mathbf{r}) = \rho^i_{bulk}\exp\left(\beta
                                    \frac{\delta F_{ex}}{\delta
                                    \rho_i(\mathbf{r})} -
                                    \beta V_{ext,i}(\mathbf{r})\right)

    The mixing parameter controls convergence stability: smaller values provide
    better stability but slower convergence, while larger values converge
    faster but may become unstable.

    Convergence is defined based on a tolerance in the change in density.

    Parameters
    ----------
    mix_parameter : float
        Mixing parameter for controlling convergence (:math:`0 < \alpha \le 1`).
    max_iterations : int
        Maximum number of iterations before stopping.
    tolerance : float
        Convergence tolerance for the density change.

    Examples
    --------
    Create a Picard iteration solver:

    .. code-block:: python

        solver = flyft.solver.PicardIteration(
            mix_parameter=0.1,
            max_iterations=1000,
            tolerance=1e-8
        )

    """

    def __init__(self, mix_parameter, max_iterations, tolerance):
        super().__init__(mix_parameter, max_iterations, tolerance)

    mix_parameter = mirror.Property(
        r"""float: Mixing parameter :math:`0 < \alpha \le 1`."""
    )
    max_iterations = mirror.Property("""int: Maximum number of iterations.""")
    tolerance = mirror.Property("""float: Convergence tolerance.""")
