# -*- coding: utf-8 -*-
"""
Functions to filter discharge signals.

.. currentmodule:: aquipy.filters

.. autosummary::
   filter_eck
   bf_eck
   filter_lynehollick
   bf_lynehollick
   filter_chapman
   bf_ukhi
   bf_chapman
   bfi
   alpha_opt
"""


import numpy as np
import math


# ------------------------------------------------------------------------------
# B A S E F L O W   F O R   E C K H A R D T
# ------------------------------------------------------------------------------


def filter_eck(alpha, data_D):
    """
    This filter is proposed in Eckhardt (2008, doi: 10.1016/j.jhydrol.2008.01.005)
    Input:
    - data_D is the data array
    - alpha is the filter parameter
    - BFImax is a parameter
    """

    Qmin = []
    Qobs7 = q_7(data_D)

    for i in range(0, len(data_D), 365):
        Qbranch = Qobs7[i : i + 365]
        Qmin.append(min(Qbranch))
    Q7_2 = np.percentile(data_D, 25)

    a = np.empty(len(data_D))
    a.fill(Q7_2)
    BFImax = bfi(np.arange(len(data_D)), data_D, a)

    # Calculate the mean over 7 days to smooth out the daily differences
    data = q_7(data_D)

    # Application of the equation
    # Initialize the vector for the baseflow
    res = np.zeros(len(data))

    # Applying the equation Eq. (6) from Eckhardt (2008)
    res[0] = min(data_D)

    for i in range(1, len(data)):
        # Applying the equation Eq. (6) from Eckhardt (2008)
        res[i] = (
            (1 - BFImax) * alpha * res[i - 1] + (1 - alpha) * BFImax * data_D[i]
        ) / (1 - alpha * BFImax)

    return res


def bf_eck(data, alpha_method="regr"):
    """
    The basflow with Eckhardt filter is calculated with two passes.
    Input
    - data is data series
    - alpha_method is the method to calculate the regraggion coefficient
        (if alpha_method = 'regr', use the traditional expression, if alpha_method = opt, use the optimized alpha)
    Output
    - baseflow after two filter passes
    """

    if alpha_method == "regr":
        # Calculate the recession coefficient with the Vogel & Kroll (1992) expression, the number of days is calculated with the N_g function
        alpha = alpha_regr(data)
    elif alpha_method == "opt":
        alpha = alpha_opt(data)
    else:
        print("You need to choose an alpha method for the regression index")

    # First pass
    QB = filter_eck(alpha, data)

    for i in range(len(QB)):
        if QB[i] > data[i]:
            QB[i] = data[i]

    return QB


# ------------------------------------------------------------------------------
# B A S E F L O W   F O R   L Y N E - H O L L I C K
# ------------------------------------------------------------------------------


def filter_lynehollick(alpha, data):
    # Fist pass filter
    res_fast = np.zeros(len(data))
    res = np.zeros(len(data))

    res[0] = min(data)
    res_fast[0] = data[0] - res[0]

    for i in range(1, len(data)):
        res_fast[i] = alpha * res_fast[i - 1] + (1 + alpha) / 2.0 * (
            data[i] - data[i - 1]
        )
        res[i] = data[i] - res_fast[i]
        if res[i] > data[i]:
            res[i] = data[i]
    return res


def bf_lynehollick(data):

    # Filter parameter
    alpha = 0.925

    # First pass
    QB1 = filter_lynehollick(alpha, data)
    # Second pass
    QB2 = np.flip(filter_lynehollick(alpha, np.flip(QB1, axis=None)))
    # Third pass
    QB = filter_lynehollick(alpha, QB2)

    return QB


# ------------------------------------------------------------------------------
# B A S E F L O W   F O R   C H A P M A N
# ------------------------------------------------------------------------------


def filter_chapman(alpha, data):
    """
    Chapman filter, presented in Chapman (1991, doi:10.1029/91WR01007)
    Input:
    - alpha is the recession coefficient
    - data is the data series
    Output:
    baseflow
    """

    if len(data) > 365:
        index_min = np.where(data[:365] == min(data[:365]))[0][0]
    else:
        index_min = 0

    qt = 0
    QB = [data[index_min] - qt]

    for i in range(index_min + 1, len(data)):
        # Applying the eq(6) from Chapman(1991)
        qt = (3 * alpha - 1) / (3 - alpha) * qt + (2) / (3 - alpha) * (
            data[i] - alpha * data[i - 1]
        )
        QB.append(data[i] - qt)

    qt = 0

    data_flip = np.flip(data)
    for i in range(index_min - 1, -1, -1):
        # Applying the eq(6) from Chapman(1991)
        qt = (3 * alpha - 1) / (3 - alpha) * qt + (2) / (3 - alpha) * (
            data_flip[-i] - alpha * data_flip[-i - 1]
        )
        QB = [data_flip[-i] - qt] + QB

    return np.array(QB)


def bf_chapman(data, alpha_method="regr"):
    """
    Application of the Chapman filter
    Input:
    - data is the data series
    - alpha_method is the method to calculate the regraggion coefficient
        (if alpha_method = 'regr', use the traditional expression, if alpha_method = opt, use the optimized alpha)
    Output:
    the baseflow series
    """

    if alpha_method == "regr":
        # Calculate the recession coefficient with the Vogel & Kroll (1992) expression, the number of days is calculated with the N_g function
        alpha = alpha_regr(data)
    elif alpha_method == "opt":
        alpha = alpha_opt(data)
    else:
        print("You need to choose an alpha method for the regression index")

    # First pass
    QB = filter_chapman(alpha, data)

    for i in range(len(QB)):
        if QB[i] > data[i]:
            QB[i] = data[i]

    return QB


# ------------------------------------------------------------------------------
# B A S E F L O W   F O R   U K H I
# ------------------------------------------------------------------------------


def bf_ukhi(data):

    # Set the number of days within calculate the minumum
    Ng = 5

    # Set the array containing the index of the minimum in Ng days
    Qimin = np.array([])
    # Find the index for the local minimum in each i-th interval of 5-days discharge
    for i in range(math.ceil(len(data) / Ng)):
        start = i * Ng
        end = i * Ng + (Ng - 1)
        if end <= len(data):
            Q5 = data[start : end + 1]
        else:
            Q5 = data[start : len(data)]
        Qimin = np.append(Qimin, np.where(Q5 == min(Q5))[0] + start)
    # Convert the float array in a int array
    Qimin = Qimin.astype(int)

    # Initialized the vector containing the index for the turning point (baseflow points) following the rule 0.9*Q[i] < [Q[i-1],Q[i+1]]
    QBindex = np.array([])
    # Find the index of the turning points
    for i in range(1, len(Qimin) - 1):
        if (
            0.9 * data[Qimin[i]] <= data[Qimin[i - 1]]
            and 0.9 * data[Qimin[i]] <= data[Qimin[i + 1]]
        ):
            QBindex = np.append(QBindex, Qimin[i])
    # Convert the QB index from float to integer
    QBindex = QBindex.astype(int)

    # Initialize the vector for the Base Flow
    QB = np.zeros(len(data))

    # The baseflow is equal to the discharge for the turning points
    for i in QBindex:
        QB[i] = data[i]

    # Define a vector containing the angular coefficient between local minima
    linearizSector = np.zeros(len(QBindex) + 1)

    # Calculate the local minimum
    for i in range(1, len(linearizSector) - 1):
        linearizSector[i] = (data[QBindex[i]] - data[QBindex[i - 1]]) / (
            QBindex[i] - QBindex[i - 1]
        )

    # Calculate the baseflow multiplying the angular coefficient with the position
    for i in range(1, len(linearizSector) - 1):
        for j in range(QBindex[i - 1] + 1, QBindex[i]):
            QB[j] = QB[QBindex[i - 1]] + linearizSector[i] * (j - QBindex[i - 1])

    # If the the local minimum is not at zero, calculate the BF for the previous indeces
    if QBindex[0] != 0:
        for i in range(QBindex[0]):
            QB[i] = i * data[QBindex[0]] / QBindex[0]

    # If the the local minimum is not at the end of observations, calculate the BF for the sequent indeces
    if QBindex[-1] != (len(data) - 1):
        for i in range(QBindex[-1] + 1, len(data)):
            QB[i] = data[QBindex[-1]] + data[QBindex[-1]] / (
                len(data) - QBindex[-1]
            ) * (QBindex[-1] - i)

    # If the linearized BF if larger than the measured discharge, than BF = measured discharge
    for i in range(len(QB)):
        if QB[i] > data[i]:
            QB[i] = data[i]

    return QB


# ------------------------------------------------------------------------------
# C A L C U L A T I O N   O F   B F I
# ------------------------------------------------------------------------------


def bfi(time, discharge, baseflow):
    return np.trapz(baseflow, x=time) / np.trapz(discharge, x=time)


# ------------------------------------------------------------------------------
# C A L C U L A T I O N   O F   T H E   R E C E S S I O N   C O N S T A N T S
# ------------------------------------------------------------------------------


def alpha_regr(data_D, rec_number=10, prop_delay=0.75):
    """
    Routine to calcuate recession constant Kb according to
    Vogel and Kroll (1992 doi:10.1029/92WR01007) Eq. (15)
    Inputs:
    - data_D is the data array
    - rec_number is the number of recession periods we want to analyze
                (the recession periods selected are the longest in data_D)
    - prop_delay is the prortion of recession period we want to analze
                (ex. if prop_delay=0.75 =, we start analyzing the last quarter of the recession period)
    Output:
    - regression costant
    """

    # Calculate the mean over 7 days to smooth out the daily differences
    data = q_7(data_D)

    # i_decr is an array for the index of decreasing discharges
    i_decr = np.array([])
    for i in range(1, len(data)):
        if data[i] < data[i - 1]:
            i_decr = np.append(i_decr, i)
    # transform the index in int
    i_decr = i_decr.astype(int)

    # i_sep contains the index of the fist and the last element of each recession period
    i_sep = np.array([i_decr[0]])
    for i in range(1, len(i_decr)):
        if i_decr[i] != i_decr[i - 1] + 1:
            i_sep = np.append(i_sep, np.array([i_decr[i - 1], i_decr[i]]))
    # add to i_sep the last element of the entire series
    i_sep = np.append(i_sep, i_decr[-1])
    # reshape the array such that [[start1, end1],[start2, end2]...]
    i_sep = np.reshape(i_sep, (int(len(i_sep) / 2), 2))

    # index_rec is a vector containing the index of i_sep and the length of the recession period
    index_rec = []
    for i in range(len(i_sep)):
        index_rec.append([i, i_sep[i, 1] - i_sep[i, 0] + 1])

    index_rec = np.array(index_rec)
    index_rec = index_rec[np.argsort(index_rec[:, 1])]

    # select the index that have the longest recession
    i_sep_star = i_sep[index_rec[-rec_number:, 0]]
    # N_delay is 3/4 of the smallest recession period from the longest recession
    N_delay = int(prop_delay * index_rec[-rec_number, 1])

    # initialize the vector kb_rec, collecting the Kb for each recession period
    kb_rec = []
    for i in range(len(i_sep_star)):
        # initialize the vector kb_vec, collecting the Kb between two subsequent discharge data
        kb_vec = []
        for l in range(i_sep_star[i, 0] + N_delay, i_sep_star[i, 1] + 1):
            # Vogel and Kroll (1992) Eq. (15)
            kb_vec.append(
                np.log(data[l - 1] - data[l]) - np.log((data[l - 1] + data[l]) / 2)
            )

        kb_rec.append(np.exp(-np.exp(np.mean(kb_vec))))

    # return the mean Kb for all recessions
    return np.mean(kb_rec)


def alpha_opt(data):
    Qmin = []
    Qobs7 = q_7(data)

    for i in range(0, len(data), 365):
        Qbranch = Qobs7[i : i + 365]
        Qmin.append(min(Qbranch))
    Qmin_index = np.where(data <= np.percentile(Qmin, 70))[0]

    def func_mean_prop(alpha):
        func = filter_chapman(alpha, data)
        return np.mean(func[Qmin_index] / Qobs7[Qmin_index] - 1)

    alpha_0 = 0.001
    alpha_a = 0.9999

    for i in range(200):
        alpha_n = alpha_a - (alpha_0 - alpha_a) / (
            func_mean_prop(alpha_0) - func_mean_prop(alpha_a)
        ) * func_mean_prop(alpha_a)
        if ((alpha_n - alpha_0) / alpha_0) <= 1e-10:
            break
        alpha_0 = alpha_n

    return alpha_n


def q_7(data):
    """
    This function gives the 7days mean
    """
    Qobs7 = np.zeros(len(data))

    for i in range(len(data) - 3):
        if i < 3:
            Qobs7[i] = np.mean(data[0 : 2 * i + 1])
            Qobs7[len(data) - (i + 1)] = np.mean(
                data[len(data) - (2 * i + 1) : len(data)]
            )
        else:
            Qobs7[i] = np.mean(data[i - 3 : i + 4])

    return Qobs7
