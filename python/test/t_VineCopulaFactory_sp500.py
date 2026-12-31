#!/usr/bin/env python
"""Port of skfolio's test_vine_copula (exact expected marginals/trees).

Adapted from skfolio's tests/test_distribution/test_multivariate/
test_vine_copula.py (BSD-3-Clause, skfolio developers), including its
S&P 500 dataset (sp500_dataset.csv.gz, copied from skfolio).

Differences vs skfolio: marginals are fitted with OpenTURNS
factories (Normal, Student) and a Nelder-Mead MLE for JohnsonSU
(otvine.JohnsonSU), selected by AIC as in skfolio's
select_univariate_dist. The vine is fitted by otvine's
VineCopulaFactory (Dissmann sequential algorithm, general R-vine)
on the marginal-CDF transformed data. Sampling, conditional
sampling and plotting checks are omitted (no counterpart APIs).
"""

import csv
import gzip
import math
import os

import openturns as ot
import openturns.testing as ott
import otvine


def _nelder_mead(func, x0, step, maxiter=2000, tol=1e-10):
    n = len(x0)
    simplex = [list(x0)]
    for i in range(n):
        point = list(x0)
        point[i] += step[i]
        simplex.append(point)
    values = [func(point) for point in simplex]
    for _ in range(maxiter):
        order = sorted(range(n + 1), key=lambda i: values[i])
        simplex = [simplex[i] for i in order]
        values = [values[i] for i in order]
        if max(abs(values[i] - values[0]) for i in range(1, n + 1)) < tol:
            break
        centroid = [sum(simplex[i][j] for i in range(n)) / n for j in range(n)]
        reflected = [centroid[j] + (centroid[j] - simplex[n][j]) for j in range(n)]
        f_reflected = func(reflected)
        if f_reflected < values[0]:
            expanded = [centroid[j] + 2.0 * (centroid[j] - simplex[n][j]) for j in range(n)]
            f_expanded = func(expanded)
            if f_expanded < f_reflected:
                simplex[n], values[n] = expanded, f_expanded
            else:
                simplex[n], values[n] = reflected, f_reflected
        elif f_reflected < values[n - 1]:
            simplex[n], values[n] = reflected, f_reflected
        else:
            contracted = [centroid[j] + 0.5 * (simplex[n][j] - centroid[j]) for j in range(n)]
            f_contracted = func(contracted)
            if f_contracted < values[n]:
                simplex[n], values[n] = contracted, f_contracted
            else:
                for i in range(1, n + 1):
                    simplex[i] = [simplex[0][j] + 0.5 * (simplex[i][j] - simplex[0][j])
                                  for j in range(n)]
                    values[i] = func(simplex[i])
    best = min(range(n + 1), key=lambda i: values[i])
    return simplex[best], values[best]


def _fit_johnsonsu(values, column):
    mean = sum(values) / len(values)
    std = math.sqrt(sum((x - mean) ** 2 for x in values) / len(values))
    median = sorted(values)[len(values) // 2]

    def neg_log_likelihood(params):
        a, log_b, loc, log_scale = params
        try:
            dist = otvine.JohnsonSU(a, math.exp(log_b), loc, math.exp(log_scale))
            return -dist.computeLogPDF(column).computeMean()[0] * len(values)
        except Exception:
            return 1e300

    opt, _ = _nelder_mead(neg_log_likelihood,
                          [0.0, 0.0, median, math.log(std)],
                          [0.1, 0.1, 0.1 * std, 0.1])
    a, b, loc, scale = opt[0], math.exp(opt[1]), opt[2], math.exp(opt[3])
    return otvine.JohnsonSU(a, b, loc, scale), {"a_": a, "b_": b, "loc_": loc, "scale_": scale}


def _fit_student(values, column):
    mean = sum(values) / len(values)
    std = math.sqrt(sum((x - mean) ** 2 for x in values) / len(values))
    median = sorted(values)[len(values) // 2]

    def neg_log_likelihood(params):
        log_nu, loc, log_scale = params
        try:
            dist = ot.Student(2.0 + math.exp(log_nu), loc, math.exp(log_scale))
            return -dist.computeLogPDF(column).computeMean()[0] * len(values)
        except Exception:
            return 1e300

    opt, _ = _nelder_mead(neg_log_likelihood,
                          [math.log(3.0), median, math.log(std)],
                          [0.1, 0.1 * std, 0.1])
    nu, loc, scale = 2.0 + math.exp(opt[0]), opt[1], math.exp(opt[2])
    return ot.Student(nu, loc, scale), {"dof_": nu, "loc_": loc, "scale_": scale}


def _load_returns():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "sp500_dataset.csv.gz")
    with gzip.open(path, "rt") as stream:
        reader = csv.reader(stream)
        next(reader)  # header
        rows = [row for row in reader if row and row[0] >= "2014-01-01"]
    prices = [[float(x) for x in row[1:]] for row in rows]
    dimension = len(prices[0])
    returns = [[prices[i][j] / prices[i - 1][j] - 1.0
                for j in range(dimension)]
               for i in range(1, len(prices))]
    return ot.Sample(returns)


expected_marginals = [
    {
        "name": "JohnsonSU",
        "params": {
            "scale_": 0.01506,
            "loc_": 0.00158,
            "a_": 0.02993,
            "b_": 1.19399,
        },
    },
    {
        "name": "JohnsonSU",
        "params": {
            "scale_": 0.03051,
            "loc_": -0.00159,
            "a_": -0.09574,
            "b_": 1.21257,
        },
    },
    {
        "name": "StudentT",
        "params": {"scale_": 0.01284, "loc_": 0.00054, "dof_": 3.32409},
    },
    {
        "name": "StudentT",
        "params": {"scale_": 0.01529, "loc_": 0.00149, "dof_": 3.2509},
    },
    {
        "name": "JohnsonSU",
        "params": {
            "scale_": 0.01302,
            "loc_": 0.00028,
            "a_": -0.01353,
            "b_": 1.11684,
        },
    },
    {
        "name": "JohnsonSU",
        "params": {
            "scale_": 0.01265,
            "loc_": -0.00108,
            "a_": -0.04587,
            "b_": 0.98439,
        },
    },
    {
        "name": "StudentT",
        "params": {"scale_": 0.00942, "loc_": 0.00119, "dof_": 3.1672},
    },
    {
        "name": "StudentT",
        "params": {"scale_": 0.00722, "loc_": 0.00062, "dof_": 3.21906},
    },
    {
        "name": "StudentT",
        "params": {"scale_": 0.01055, "loc_": 0.00053, "dof_": 3.01599},
    },
    {
        "name": "StudentT",
        "params": {"scale_": 0.00685, "loc_": 0.00074, "dof_": 2.88268},
    },
    {
        "name": "StudentT",
        "params": {"scale_": 0.01011, "loc_": 0.00084, "dof_": 3.0279},
    },
    {
        "name": "StudentT",
        "params": {"scale_": 0.00894, "loc_": 0.00055, "dof_": 3.37539},
    },
    {
        "name": "JohnsonSU",
        "params": {
            "scale_": 0.01307,
            "loc_": 0.00121,
            "a_": 0.01063,
            "b_": 1.15195,
        },
    },
    {
        "name": "StudentT",
        "params": {"scale_": 0.00709, "loc_": 0.00071, "dof_": 3.23259},
    },
    {
        "name": "JohnsonSU",
        "params": {
            "scale_": 0.01127,
            "loc_": -0.00031,
            "a_": -0.05647,
            "b_": 1.17291,
        },
    },
    {
        "name": "StudentT",
        "params": {"scale_": 0.0071, "loc_": 0.0006, "dof_": 3.09206},
    },
    {
        "name": "JohnsonSU",
        "params": {
            "scale_": 0.04371,
            "loc_": -0.00742,
            "a_": -0.20311,
            "b_": 1.47876,
        },
    },
    {
        "name": "StudentT",
        "params": {"scale_": 0.01012, "loc_": 0.00093, "dof_": 3.15962},
    },
    {
        "name": "StudentT",
        "params": {"scale_": 0.00784, "loc_": 0.00052, "dof_": 3.03197},
    },
    {
        "name": "JohnsonSU",
        "params": {
            "scale_": 0.01273,
            "loc_": -0.0002,
            "a_": -0.0341,
            "b_": 1.11558,
        },
    },
]


expected_trees = [
    [
        (0, 12, set(), "StudentTCopula", (0.658, 2.677)),
        (1, 12, set(), "GumbelCopula", (1.471, 180)),
        (2, 8, set(), "StudentTCopula", (0.898, 3.068)),
        (3, 6, set(), "StudentTCopula", (0.553, 4.8)),
        (4, 8, set(), "StudentTCopula", (0.546, 4.011)),
        (4, 19, set(), "StudentTCopula", (0.853, 3.463)),
        (5, 8, set(), "StudentTCopula", (0.557, 3.463)),
        (6, 8, set(), "StudentTCopula", (0.457, 3.714)),
        (6, 12, set(), "StudentTCopula", (0.509, 3.833)),
        (6, 18, set(), "StudentTCopula", (0.454, 3.78)),
        (7, 11, set(), "StudentTCopula", (0.577, 4.002)),
        (7, 15, set(), "StudentTCopula", (0.517, 3.898)),
        (7, 17, set(), "StudentTCopula", (0.48, 3.838)),
        (9, 13, set(), "StudentTCopula", (0.745, 3.431)),
        (10, 14, set(), "StudentTCopula", (0.553, 3.791)),
        (11, 14, set(), "StudentTCopula", (0.598, 4.852)),
        (13, 15, set(), "StudentTCopula", (0.675, 3.75)),
        (15, 18, set(), "StudentTCopula", (0.472, 4.93)),
        (16, 19, set(), "StudentTCopula", (0.495, 5.371)),
    ],
    [
        (0, 1, {12}, "StudentTCopula", (0.215, 12.542)),
        (0, 6, {12}, "StudentTCopula", (0.181, 18.598)),
        (2, 5, {8}, "GaussianCopula", 0.109),
        (3, 8, {6}, "StudentTCopula", (0.26, 11.079)),
        (8, 19, {4}, "StudentTCopula", (0.196, 9.264)),
        (4, 5, {8}, "StudentTCopula", (0.27, 11.093)),
        (4, 6, {8}, "StudentTCopula", (0.113, 7.479)),
        (4, 16, {19}, "StudentTCopula", (0.153, 16.45)),
        (8, 12, {6}, "StudentTCopula", (0.275, 4.443)),
        (12, 18, {6}, "StudentTCopula", (0.165, 8.678)),
        (6, 15, {18}, "StudentTCopula", (0.264, 6.968)),
        (11, 17, {7}, "StudentTCopula", (0.215, 7.467)),
        (7, 14, {11}, "StudentTCopula", (0.325, 7.324)),
        (15, 17, {7}, "StudentTCopula", (0.176, 11.657)),
        (7, 13, {15}, "StudentTCopula", (0.276, 8.221)),
        (9, 15, {13}, "StudentTCopula", (0.286, 7.061)),
        (10, 11, {14}, "StudentTCopula", (0.35, 10.278)),
        (13, 18, {15}, "StudentTCopula", (0.238, 10.944)),
    ],
    [
        (1, 6, {0, 12}, "GaussianCopula", 0.085),
        (0, 8, {12, 6}, "GumbelCopula", (1.115, 180)),
        (2, 4, {8, 5}, "StudentTCopula", (0.067, 13.277)),
        (3, 4, {8, 6}, "StudentTCopula", (0.083, 21.881)),
        (19, 5, {8, 4}, "StudentTCopula", (0.138, 15.661)),
        (8, 16, {19, 4}, "IndependentCopula", None),
        (5, 6, {8, 4}, "StudentTCopula", (0.085, 12.993)),
        (4, 12, {8, 6}, "StudentTCopula", (0.118, 12.096)),
        (8, 18, {12, 6}, "StudentTCopula", (0.065, 17.316)),
        (12, 15, {18, 6}, "StudentTCopula", (0.231, 8.472)),
        (6, 13, {18, 15}, "StudentTCopula", (0.187, 8.708)),
        (17, 14, {11, 7}, "StudentTCopula", (0.183, 12.224)),
        (11, 15, {17, 7}, "StudentTCopula", (0.141, 13.679)),
        (7, 10, {11, 14}, "StudentTCopula", (0.278, 18.24)),
        (17, 13, {7, 15}, "GumbelCopula", (1.079, 180)),
        (7, 9, {13, 15}, "StudentTCopula", (0.107, 10.433)),
        (7, 18, {13, 15}, "StudentTCopula", (0.149, 14.702)),
    ],
    [
        (1, 8, {0, 12, 6}, "GaussianCopula", 0.069),
        (0, 18, {8, 12, 6}, "GaussianCopula", 0.057),
        (2, 6, {8, 4, 5}, "IndependentCopula", None),
        (3, 5, {8, 4, 6}, "GaussianCopula", 0.07),
        (3, 12, {8, 4, 6}, "ClaytonCopula", (0.069, 180)),
        (5, 16, {8, 19, 4}, "StudentTCopula", (0.066, 15.992)),
        (19, 6, {8, 4, 5}, "IndependentCopula", None),
        (4, 18, {8, 12, 6}, "StudentTCopula", (0.067, 11.861)),
        (8, 15, {18, 12, 6}, "StudentTCopula", (0.07, 10.413)),
        (12, 13, {18, 6, 15}, "StudentTCopula", (0.169, 12.941)),
        (6, 7, {18, 13, 15}, "StudentTCopula", (0.157, 13.95)),
        (14, 15, {17, 11, 7}, "StudentTCopula", (0.081, 18.335)),
        (17, 10, {11, 14, 7}, "StudentTCopula", (0.132, 24.724)),
        (11, 13, {17, 7, 15}, "GumbelCopula", (1.055, 180)),
        (17, 9, {7, 13, 15}, "StudentTCopula", (0.059, 13.694)),
        (17, 18, {7, 13, 15}, "StudentTCopula", (0.136, 16.533)),
    ],
    [
        (1, 18, {0, 8, 12, 6}, "IndependentCopula", None),
        (0, 4, {8, 18, 12, 6}, "IndependentCopula", None),
        (2, 3, {8, 4, 5, 6}, "StudentTCopula", (0.075, 18.971)),
        (2, 19, {8, 4, 5, 6}, "IndependentCopula", None),
        (5, 12, {8, 3, 4, 6}, "StudentTCopula", (0.049, 23.594)),
        (3, 18, {8, 4, 12, 6}, "StudentTCopula", (0.108, 13.488)),
        (16, 6, {8, 19, 4, 5}, "StudentTCopula", (-0.0434, 16.57)),
        (4, 15, {8, 18, 12, 6}, "StudentTCopula", (0.057, 11.517)),
        (8, 13, {18, 12, 6, 15}, "IndependentCopula", None),
        (12, 7, {18, 13, 6, 15}, "StudentTCopula", (0.138, 22.121)),
        (6, 17, {18, 15, 13, 7}, "StudentTCopula", (0.231, 20.335)),
        (15, 10, {17, 11, 14, 7}, "IndependentCopula", None),
        (14, 13, {17, 11, 15, 7}, "GaussianCopula", 0.043),
        (11, 9, {17, 15, 13, 7}, "GumbelCopula", (1.032, 180)),
        (9, 18, {17, 15, 13, 7}, "IndependentCopula", None),
    ],
    [
        (1, 4, {0, 6, 8, 12, 18}, "GaussianCopula", 0.074),
        (0, 3, {4, 6, 8, 12, 18}, "GaussianCopula", 0.137),
        (3, 19, {2, 4, 5, 6, 8}, "IndependentCopula", None),
        (2, 12, {3, 4, 5, 6, 8}, "IndependentCopula", None),
        (2, 16, {4, 5, 6, 8, 19}, "GaussianCopula", 0.097),
        (5, 18, {3, 4, 6, 8, 12}, "StudentTCopula", (0.053, 28.25)),
        (3, 15, {4, 6, 8, 12, 18}, "StudentTCopula", (-0.059, 24.602)),
        (4, 13, {6, 8, 12, 15, 18}, "StudentTCopula", (0.06, 23.614)),
        (8, 7, {6, 12, 13, 15, 18}, "StudentTCopula", (0.158, 16.712)),
        (12, 17, {6, 7, 13, 15, 18}, "GaussianCopula", 0.182),
        (6, 9, {7, 13, 15, 17, 18}, "GumbelCopula", (1.03, 0)),
        (10, 13, {7, 11, 14, 15, 17}, "IndependentCopula", None),
        (14, 9, {7, 11, 13, 15, 17}, "IndependentCopula", None),
        (11, 18, {7, 9, 13, 15, 17}, "IndependentCopula", None),
    ],
    [
        (1, 3, {0, 4, 6, 8, 12, 18}, "ClaytonCopula", (0.135, 0)),
        (0, 5, {3, 4, 6, 8, 12, 18}, "StudentTCopula", (0.093, 28.737)),
        (19, 12, {2, 3, 4, 5, 6, 8}, "IndependentCopula", None),
        (3, 16, {2, 4, 5, 6, 8, 19}, "GaussianCopula", 0.09),
        (2, 18, {3, 4, 5, 6, 8, 12}, "IndependentCopula", None),
        (5, 15, {3, 4, 6, 8, 12, 18}, "IndependentCopula", None),
        (3, 13, {4, 6, 8, 12, 15, 18}, "GaussianCopula", -0.057),
        (4, 7, {6, 8, 12, 13, 15, 18}, "GumbelCopula", (1.053, 0)),
        (8, 17, {6, 7, 12, 13, 15, 18}, "StudentTCopula", (0.217, 10.815)),
        (12, 9, {6, 7, 13, 15, 17, 18}, "IndependentCopula", None),
        (6, 11, {7, 9, 13, 15, 17, 18}, "IndependentCopula", None),
        (10, 9, {7, 11, 13, 14, 15, 17}, "IndependentCopula", None),
        (14, 18, {7, 9, 11, 13, 15, 17}, "IndependentCopula", None),
    ],
    [
        (1, 5, {0, 3, 4, 6, 8, 12, 18}, "IndependentCopula", None),
        (0, 15, {3, 4, 5, 6, 8, 12, 18}, "IndependentCopula", None),
        (12, 16, {2, 3, 4, 5, 6, 8, 19}, "IndependentCopula", None),
        (19, 18, {2, 3, 4, 5, 6, 8, 12}, "IndependentCopula", None),
        (2, 15, {3, 4, 5, 6, 8, 12, 18}, "GaussianCopula", -0.079),
        (5, 13, {3, 4, 6, 8, 12, 15, 18}, "StudentTCopula", (0.044, 31.282)),
        (3, 7, {4, 6, 8, 12, 13, 15, 18}, "IndependentCopula", None),
        (4, 17, {6, 7, 8, 12, 13, 15, 18}, "StudentTCopula", (0.052, 31.787)),
        (8, 9, {6, 7, 12, 13, 15, 17, 18}, "StudentTCopula", (0.153, 10.724)),
        (12, 11, {6, 7, 9, 13, 15, 17, 18}, "StudentTCopula", (0.093, 26.646)),
        (6, 14, {7, 9, 11, 13, 15, 17, 18}, "GaussianCopula", 0.087),
        (10, 18, {7, 9, 11, 13, 14, 15, 17}, "IndependentCopula", None),
    ],
    [
        (1, 15, {0, 3, 4, 5, 6, 8, 12, 18}, "GaussianCopula", -0.07),
        (0, 13, {3, 4, 5, 6, 8, 12, 15, 18}, "GaussianCopula", 0.096),
        (16, 18, {2, 3, 4, 5, 6, 8, 12, 19}, "GaussianCopula", -0.053),
        (19, 15, {2, 3, 4, 5, 6, 8, 12, 18}, "IndependentCopula", None),
        (
            2,
            13,
            {3, 4, 5, 6, 8, 12, 15, 18},
            "ClaytonCopula",
            (0.087, 90),
        ),
        (5, 7, {3, 4, 6, 8, 12, 13, 15, 18}, "IndependentCopula", None),
        (3, 17, {4, 6, 7, 8, 12, 13, 15, 18}, "IndependentCopula", None),
        (4, 9, {6, 7, 8, 12, 13, 15, 17, 18}, "StudentTCopula", (0.149, 24.452)),
        (8, 11, {6, 7, 9, 12, 13, 15, 17, 18}, "StudentTCopula", (0.099, 32.757)),
        (12, 14, {6, 7, 9, 11, 13, 15, 17, 18}, "StudentTCopula", (0.052, 22.87)),
        (6, 10, {7, 9, 11, 13, 14, 15, 17, 18}, "IndependentCopula", None),
    ],
    [
        (1, 13, {0, 3, 4, 5, 6, 8, 12, 15, 18}, "GaussianCopula", -0.069),
        (0, 2, {3, 4, 5, 6, 8, 12, 13, 15, 18}, "IndependentCopula", None),
        (
            16,
            15,
            {2, 3, 4, 5, 6, 8, 12, 18, 19},
            "StudentTCopula",
            (-0.055, 18.329),
        ),
        (
            19,
            13,
            {2, 3, 4, 5, 6, 8, 12, 15, 18},
            "GumbelCopula",
            (1.031, 180),
        ),
        (
            2,
            7,
            {3, 4, 5, 6, 8, 12, 13, 15, 18},
            "ClaytonCopula",
            (0.057, 270),
        ),
        (5, 17, {3, 4, 6, 7, 8, 12, 13, 15, 18}, "IndependentCopula", None),
        (3, 9, {4, 6, 7, 8, 12, 13, 15, 17, 18}, "GaussianCopula", -0.05),
        (
            4,
            11,
            {6, 7, 8, 9, 12, 13, 15, 17, 18},
            "StudentTCopula",
            (0.093, 25.269),
        ),
        (
            8,
            14,
            {6, 7, 9, 11, 12, 13, 15, 17, 18},
            "StudentTCopula",
            (0.082, 15.969),
        ),
        (
            12,
            10,
            {6, 7, 9, 11, 13, 14, 15, 17, 18},
            "StudentTCopula",
            (0.108, 31.967),
        ),
    ],
    [
        (
            1,
            2,
            {0, 3, 4, 5, 6, 8, 12, 13, 15, 18},
            "StudentTCopula",
            (0.084, 24.929),
        ),
        (0, 19, {2, 3, 4, 5, 6, 8, 12, 13, 15, 18}, "IndependentCopula", None),
        (16, 13, {2, 3, 4, 5, 6, 8, 12, 15, 18, 19}, "GaussianCopula", -0.071),
        (19, 7, {2, 3, 4, 5, 6, 8, 12, 13, 15, 18}, "IndependentCopula", None),
        (2, 17, {3, 4, 5, 6, 7, 8, 12, 13, 15, 18}, "IndependentCopula", None),
        (
            5,
            9,
            {3, 4, 6, 7, 8, 12, 13, 15, 17, 18},
            "StudentTCopula",
            (0.072, 29.067),
        ),
        (3, 11, {4, 6, 7, 8, 9, 12, 13, 15, 17, 18}, "IndependentCopula", None),
        (4, 14, {6, 7, 8, 9, 11, 12, 13, 15, 17, 18}, "IndependentCopula", None),
        (
            8,
            10,
            {6, 7, 9, 11, 12, 13, 14, 15, 17, 18},
            "StudentTCopula",
            (-0.047, 41.265),
        ),
    ],
    [
        (1, 19, {0, 2, 3, 4, 5, 6, 8, 12, 13, 15, 18}, "GaussianCopula", -0.062),
        (
            0,
            16,
            {2, 3, 4, 5, 6, 8, 12, 13, 15, 18, 19},
            "GumbelCopula",
            (1.029, 180),
        ),
        (16, 7, {2, 3, 4, 5, 6, 8, 12, 13, 15, 18, 19}, "GaussianCopula", -0.08),
        (19, 17, {2, 3, 4, 5, 6, 7, 8, 12, 13, 15, 18}, "IndependentCopula", None),
        (2, 9, {3, 4, 5, 6, 7, 8, 12, 13, 15, 17, 18}, "IndependentCopula", None),
        (5, 11, {3, 4, 6, 7, 8, 9, 12, 13, 15, 17, 18}, "IndependentCopula", None),
        (3, 14, {4, 6, 7, 8, 9, 11, 12, 13, 15, 17, 18}, "IndependentCopula", None),
        (
            4,
            10,
            {6, 7, 8, 9, 11, 12, 13, 14, 15, 17, 18},
            "IndependentCopula",
            None,
        ),
    ],
    [
        (1, 16, {0, 2, 3, 4, 5, 6, 8, 12, 13, 15, 18, 19}, "GaussianCopula", 0.073),
        (
            0,
            7,
            {2, 3, 4, 5, 6, 8, 12, 13, 15, 16, 18, 19},
            "IndependentCopula",
            None,
        ),
        (
            16,
            17,
            {2, 3, 4, 5, 6, 7, 8, 12, 13, 15, 18, 19},
            "StudentTCopula",
            (-0.044, 25.049),
        ),
        (
            19,
            9,
            {2, 3, 4, 5, 6, 7, 8, 12, 13, 15, 17, 18},
            "IndependentCopula",
            None,
        ),
        (
            2,
            11,
            {3, 4, 5, 6, 7, 8, 9, 12, 13, 15, 17, 18},
            "IndependentCopula",
            None,
        ),
        (
            5,
            14,
            {3, 4, 6, 7, 8, 9, 11, 12, 13, 15, 17, 18},
            "StudentTCopula",
            (0.054, 20.005),
        ),
        (
            3,
            10,
            {4, 6, 7, 8, 9, 11, 12, 13, 14, 15, 17, 18},
            "IndependentCopula",
            None,
        ),
    ],
    [
        (
            1,
            7,
            {0, 2, 3, 4, 5, 6, 8, 12, 13, 15, 16, 18, 19},
            "IndependentCopula",
            None,
        ),
        (
            0,
            17,
            {2, 3, 4, 5, 6, 7, 8, 12, 13, 15, 16, 18, 19},
            "GaussianCopula",
            0.065,
        ),
        (
            16,
            9,
            {2, 3, 4, 5, 6, 7, 8, 12, 13, 15, 17, 18, 19},
            "IndependentCopula",
            None,
        ),
        (
            19,
            11,
            {2, 3, 4, 5, 6, 7, 8, 9, 12, 13, 15, 17, 18},
            "IndependentCopula",
            None,
        ),
        (
            2,
            14,
            {3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 15, 17, 18},
            "IndependentCopula",
            None,
        ),
        (
            5,
            10,
            {3, 4, 6, 7, 8, 9, 11, 12, 13, 14, 15, 17, 18},
            "IndependentCopula",
            None,
        ),
    ],
    [
        (
            1,
            17,
            {0, 2, 3, 4, 5, 6, 7, 8, 12, 13, 15, 16, 18, 19},
            "IndependentCopula",
            None,
        ),
        (
            0,
            9,
            {2, 3, 4, 5, 6, 7, 8, 12, 13, 15, 16, 17, 18, 19},
            "GumbelCopula",
            (1.033, 270),
        ),
        (
            16,
            11,
            {2, 3, 4, 5, 6, 7, 8, 9, 12, 13, 15, 17, 18, 19},
            "IndependentCopula",
            None,
        ),
        (
            19,
            14,
            {2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 15, 17, 18},
            "IndependentCopula",
            None,
        ),
        (
            2,
            10,
            {3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 14, 15, 17, 18},
            "IndependentCopula",
            None,
        ),
    ],
    [
        (
            1,
            9,
            {0, 2, 3, 4, 5, 6, 7, 8, 12, 13, 15, 16, 17, 18, 19},
            "IndependentCopula",
            None,
        ),
        (
            0,
            11,
            {2, 3, 4, 5, 6, 7, 8, 9, 12, 13, 15, 16, 17, 18, 19},
            "IndependentCopula",
            None,
        ),
        (
            16,
            14,
            {2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 15, 17, 18, 19},
            "GaussianCopula",
            0.053,
        ),
        (
            19,
            10,
            {2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 14, 15, 17, 18},
            "IndependentCopula",
            None,
        ),
    ],
    [
        (
            1,
            11,
            {0, 2, 3, 4, 5, 6, 7, 8, 9, 12, 13, 15, 16, 17, 18, 19},
            "IndependentCopula",
            None,
        ),
        (
            0,
            14,
            {2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 15, 16, 17, 18, 19},
            "IndependentCopula",
            None,
        ),
        (
            16,
            10,
            {2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 14, 15, 17, 18, 19},
            "IndependentCopula",
            None,
        ),
    ],
    [
        (
            1,
            14,
            {0, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 15, 16, 17, 18, 19},
            "GaussianCopula",
            0.044,
        ),
        (
            0,
            10,
            {2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 14, 15, 16, 17, 18, 19},
            "IndependentCopula",
            None,
        ),
    ],
    [
        (
            1,
            10,
            {0, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 14, 15, 16, 17, 18, 19},
            "IndependentCopula",
            None,
        )
    ],
]


def _fit_marginals(sample):
    fitted = []
    for j in range(sample.getDimension()):
        column = sample.getMarginal(j)
        values = [point[0] for point in column]
        candidates = []
        normal = ot.NormalFactory().build(column)
        candidates.append(("Gaussian", normal, 2,
                           {"mean_": normal.getMean()[0],
                            "scale_": normal.getStandardDeviation()[0]}))
        student, student_params = _fit_student(values, column)
        candidates.append(("StudentT", student, 3, student_params))
        johnsonsu, johnson_params = _fit_johnsonsu(values, column)
        candidates.append(("JohnsonSU", johnsonsu, 4, johnson_params))
        best = min(candidates,
                   key=lambda item: 2.0 * item[2]
                   - 2.0 * item[1].computeLogPDF(column).computeMean()[0] * len(values))
        fitted.append(best)
    return fitted


def _edge_family_and_params(copula):
    """(family name, rotation, params) from a fitted pair-copula."""
    text = str(copula)
    rotation = 0
    for rot in (90, 180, 270):
        if f"rotation={rot}" in text:
            rotation = rot
            break
    params = copula.getParameter()
    for name in ("NormalCopula", "StudentCopula", "ClaytonCopula",
                 "GumbelCopula", "Joe93Copula", "FrankCopula"):
        if name in text:
            return name, rotation, params
    return "IndependentCopula", rotation, params


sample = _load_returns()
assert sample.getSize() == 2263
assert sample.getDimension() == 20

fitted_marginals = _fit_marginals(sample)
for i, expected in enumerate(expected_marginals):
    name, _dist, _k, params = fitted_marginals[i]
    assert name == expected["name"], f"marginal {i}: {name} != {expected['name']}"
    for key, expected_value in expected["params"].items():
        ott.assert_almost_equal(params[key], expected_value, 1e-5, 1e-3)

# Transform to uniform marginals via the fitted marginal CDFs
uniforms = ot.Sample(sample.getSize(), sample.getDimension())
for j in range(sample.getDimension()):
    dist = fitted_marginals[j][1]
    column = sample.getMarginal(j)
    for i in range(sample.getSize()):
        uniforms[i, j] = min(max(dist.computeCDF(column[i])[0]
                                 if isinstance(dist.computeCDF(column[i]), ot.Point)
                                 else dist.computeCDF(column[i]), 0.0), 1.0)

factory = otvine.VineCopulaFactory()
fitted = factory.buildAsVineCopula(uniforms)
print(fitted)

family_map = {
    "GaussianCopula": "NormalCopula",
    "StudentTCopula": "StudentCopula",
    "ClaytonCopula": "ClaytonCopula",
    "GumbelCopula": "GumbelCopula",
    "IndependentCopula": "IndependentCopula",
}
edges_by_level = {}
for edge in fitted.getEdges():
    edges_by_level.setdefault(len(edge.conditioning), {})[
        (frozenset((fitted.getComponentId(edge.first),
                    fitted.getComponentId(edge.second))),
         frozenset(fitted.getComponentId(name) for name in edge.conditioning))] = edge

for level, expected_level in enumerate(expected_trees):
    fitted_level = edges_by_level.get(level, {})
    assert len(fitted_level) == len(expected_level), (
        f"tree {level}: {len(fitted_level)} edges != {len(expected_level)}")
    for (a, b, conditioning, family, expected_param) in expected_level:
        key = (frozenset((a, b)), frozenset(conditioning))
        assert key in fitted_level, f"tree {level} edge {(a, b, conditioning)} missing"
        edge = fitted_level[key]
        copula_family, rotation, params = _edge_family_and_params(edge.getCopula())
        assert copula_family == family_map[family], (
            f"tree {level} edge {(a, b)}: {copula_family} != {family}")
        if expected_param is None:
            continue
        if family == "GaussianCopula":
            ott.assert_almost_equal(params[0], expected_param, 1e-2, 1e-8)
        elif family == "StudentTCopula":
            ott.assert_almost_equal(params[1], expected_param[0], 1e-2, 1e-8)
            ott.assert_almost_equal(params[0], expected_param[1], 1e-2, 1e-8)
        else:
            ott.assert_almost_equal(params[0], expected_param[0], 1e-2, 1e-8)
            assert rotation == expected_param[1], (
                f"tree {level} edge {(a, b)}: rotation {rotation} != {expected_param[1]}")

drawn = fitted.getSample(100)
assert drawn.getSize() == 100
assert drawn.getDimension() == 20

print("All tests passed!")
