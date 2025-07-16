import numpy as np
import statsmodels.api as sm

def lowess_ci(x, y, eval_x, N=500, conf_interval=0.95, frac=0.7, 
              seed=614, lowess_kw=None):
    """
    Perform lowess smoothing and determine a confidence interval by
        bootstrap resampling.

    This module is largely based on an example from the statsmodels manual.
    link:
    https://www.statsmodels.org/dev/examples/notebooks/generated/lowess.html

    Parameters
    ----------
    x : array_like
        The independent variable
    y : array_like
        The dependent variable
    eval_x : array_like
        The interval to perform lowess. This variable cannot
        exceed x (i.e., x.max()>=eval_x>=x.min())
    N : array_like, optional
        The number of iteration for bootstrap resampling. Default is 500.
    conf_interval : float, optional
        The confidence interval to compute. Default is 0.95 or 95% CI.
    frac : float, optional
        The smoothing factor. Default is 0.7.
    seed : int, optional
        If not None, set a seed number for the random number generator for
        reproducibility. Default is 614.

    Other Parameters
    ----------------
    **lowess_kw : dict, optional
        All other keyword argument to pass on sm.lowess().

    Returns
    -------
    smoothed_mean : array_like
        The bootstrapped lowess. This variable is produced by taking the
        mean of all produced lowess curve in the bootstrap iterations.
    smoothed : array_lik
        The conventional lowess.
    bottom : array_like
        The lower boundary of the computed confidence interval.
    top : array_like
        The upper boundary of the computed confidence interval.
    smoothed_values : ndarray
        A matrix with a size of (N, len(x)) that contains all the generated
        lowess curve.
    """
    if seed:
        rng = np.random.default_rng(seed)
    else:
        rng = np.random.default_rng()

    # Lowess smoothing
    smoothed = sm.nonparametric.lowess(exog=x, endog=y, xvals=eval_x,
                frac=frac)

    # Perform bootstrap resamplings of the data
    # and  evaluate the smoothing at a fixed set of points
    smoothed_values = np.empty((N, len(eval_x)))
    for i in range(N):
        sample = rng.choice(len(x), int(0.8*len(x)), replace=True)
        sampled_x = x[sample]
        sampled_y = y[sample]

        smoothed_values[i] = sm.nonparametric.lowess(exog=sampled_x,
                                                     endog=sampled_y,
                                                     xvals=eval_x,
                                                     frac=frac)

    # Get the confidence interval
    sorted_values = np.sort(smoothed_values, axis=0)
    bound = int(N * (1 - conf_interval) / 2)
    bottom = sorted_values[bound - 1]
    top = sorted_values[-bound]

    # Get the mean of all bootstrapped values
    smoothed_mean = np.mean(sorted_values, axis=0)

    return smoothed_mean, smoothed, bottom, top, smoothed_values