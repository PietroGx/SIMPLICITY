# This file is part of SIMPLICITY
# Copyright (C) 2025 Pietro Gerletti
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program. If not, see <https://www.gnu.org/licenses/>.

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Jul 29 13:26:33 2022

@author: pi
"""
import numpy as np
import scipy
import scipy.linalg
import scipy.optimize

def get_B(tau_1, tau_2, tau_3, tau_4, k_d):
    '''
    Generate the matrix that defines the intra-host model of SARS-CoV-2 
    pathogenesis with diagnosis
    '''
    n_1, n_2, n_3, n_4 = 5, 1, 13, 1
    
    compartments = [[n_1,tau_1],
                    [n_2,tau_2],
                    [n_3,tau_3],
                    [n_4,tau_4]]
    
    dim = np.sum([i[0] for i in compartments])+1 
    B = np.zeros((dim,dim))
    
    start = 0
    comp = 0
    for c in compartments:
        comp = comp + c[0]
        r = c[0]/c[1]
        for i in range(start,comp+1):
            if 5 <= i <=19:
                B[i][i] = - (r+k_d)
            else:
                B[i][i] = -r
            
            if B[i][i-1] == 0: 
                B[i][i-1]= r
            B[i][-1] = 0
        start = start+c[0]
    return B

def get_diagnosis_rate_in_percent(tau_1, tau_2, tau_3, tau_4, k_d):
    '''
    refer to method paper to read the math behind this.
    '''
    y = np.zeros((1,21))
    y[0][5:20] = k_d
    B = get_B(tau_1, tau_2, tau_3, tau_4, k_d)
    B_aug = np.concatenate((B,y))
    z = np.zeros((22,1))
    B_aug = np.concatenate((B_aug,z),axis=1)
    # (e^A)^n = e^(nA) for integer n, so one expm replaces expm + a matrix power
    Bt = scipy.linalg.expm(1000 * B_aug)
    p_t0 = np.zeros((1,22))[0]
    p_t0[0] = 1
    prob_t = np.matmul(Bt,p_t0) 
    return prob_t[-1]    

K_D_RULE = "brentq-v1"  # replaces "linear-search-v0" (step 1e-4, tolerance 1e-3, rounded)
K_D_MAX = 10.0


def get_k_d_from_diagnosis_rate(target_diagnosis_rate_in_percent, tau_1, tau_2, tau_3, tau_4):
    """
    k_d whose diagnosis rate (0-1) equals the target: brentq on the rate minus
    the target, which is monotone in k_d from 0 (k_d=0) towards 1. Not rounded.
    A target of 0 gives k_d 0 exactly. Raises ValueError for a target that
    cannot be bracketed in (0, K_D_MAX].
    """
    target = float(target_diagnosis_rate_in_percent)
    f = lambda k_d: get_diagnosis_rate_in_percent(tau_1, tau_2, tau_3, tau_4, k_d) - target
    if target == 0.0:
        return 0.0
    if not 0.0 < target < 1.0:
        raise ValueError(f"diagnosis rate target {target} is outside [0, 1)")
    hi = 1e-3
    while f(hi) <= 0:
        if hi >= K_D_MAX:
            raise ValueError(f"diagnosis rate target {target} not reached at k_d={K_D_MAX} "
                             f"(tau_3={tau_3}): above the rate's upper limit")
        hi = min(hi * 10, K_D_MAX)
    return float(scipy.optimize.brentq(f, 0.0, hi, xtol=1e-15, rtol=1e-14, maxiter=200))
