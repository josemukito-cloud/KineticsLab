import numpy as np
from kinetics_plots import Reaction, plot_reactions


def test_legacy_wrapper_includes_initial_point_and_returns_matrix():
    reaction = Reaction({"A": 1}, {"B": 1}, 0.5)
    fig, matrix, time = plot_reactions(
        [reaction], {"A": 1.0}, time_step=0.1, time_range=[0, 1], return_matrices=True
    )
    assert time[0] == 0
    assert matrix.shape == (len(time), 2)
    assert np.isclose(matrix[0, 0], 1.0)
    import matplotlib.pyplot as plt
    plt.close(fig)


def test_flux_plot_returns_figure_and_axis():
    from kineticslab import ReactionNetwork, simulate, plot_fluxes
    network = ReactionNetwork([Reaction({"A": 1}, {"B": 1}, 0.5)])
    result = simulate(network, {"A": 1.0}, (0, 1), output_points=20)
    fig, ax = plot_fluxes(result, direction="net")
    assert len(ax.lines) == 2  # one reaction line and the zero reference line
    import matplotlib.pyplot as plt
    plt.close(fig)
