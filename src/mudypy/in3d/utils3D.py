# -*- coding: utf-8 -*-
"""
Created on Fri Dec 15 15:00:32 2023

@author: F.RENAUD and A.DEBARBOUILLE
"""

import os
import pickle
import sys
import numpy as np
from scipy.linalg import block_diag
pi = np.pi
I_3 = np.eye(3)
I_4 = np.eye(4)
I_43_inf = np.eye(4, 3, -1)
zer3 = np.zeros(3)
zer33 = np.zeros((3, 3))
zer34 = np.zeros((3, 4))
zer4 = np.zeros(4)
zer7 = np.zeros(7)
zer37 = np.zeros((3, 7))
zer77 = np.zeros((7, 7))
zer8 = np.zeros(8)
zer88 = np.zeros((8, 8))
q_id = np.array([1, 0, 0, 0])
MatConj = -I_4.copy()
MatConj[0, 0] = 1

# Functions
# Matrixes useful for calculations


def quat_conjugate(quat):
    """
    Summary.

    Parameters
    ----------
    quat : np.array of dimension 1 x 4
        The quaternion of which we want the conjugate.

    Returns
    -------
    conjugate : np.array of dimension 1 x 4
        The conjugate quaternion.
    """
    p_et    = -quat
    p_et[0] =  quat[0]
    return p_et


def quat_tilde(p):
    """
    Summary.

    Parameters
    ----------
    p : np.array of dimension 1 x 4
        A quaternion

    Returns
    -------
    np.array of dimension 3 x 3
    """
    p1 = p[1]
    p2 = p[2]
    p3 = p[3]

    return np.array([[  0, -p3,  p2],
                     [ p3,   0, -p1],
                     [-p2,  p1,   0]])


def E_quat_plus(p):
    """
    Summary.

    Parameters
    ----------
    p : np.array of dimension 1 x 4
        A quaternion

    Returns
    -------
    np.array of dimension 4 x 3
    """
    p0 = p[0]
    p1 = p[1]
    p2 = p[2]
    p3 = p[3]

    return np.array([[-p1,  p0, -p3,  p2],
                     [-p2,  p3,  p0, -p1],
                     [-p3, -p2,  p1,  p0]])


def E_quat_minus(p):
    """
    Summary.

    Parameters
    ----------
    p : np.array of dimension 1 x 4
        A quaternion

    Returns
    -------
    np.array of dimension 3 x 4
    """
    p0 = p[0]
    p1 = p[1]
    p2 = p[2]
    p3 = p[3]

    return np.array([[-p1,  p0,  p3, -p2],
                     [-p2, -p3,  p0,  p1],
                     [-p3,  p2, -p1,  p0]])


def quat_plus(p):
    """
    Summary.

    Parameters
    ----------
    p : np.array of dimension 1 x 4
        A quaternion

    Returns
    -------
    np.array of dimension 4 x 4
    """
    p0 = p[0]
    p1 = p[1]
    p2 = p[2]
    p3 = p[3]

    return np.array([[p0, -p1, -p2, -p3],
                     [p1,  p0, -p3,  p2],
                     [p2,  p3,  p0, -p1],
                     [p3, -p2,  p1,  p0]])


def quat_minus(p):
    """
    Summary.

    Parameters
    ----------
    p : np.array of dimension 1 x 4
        A quaternion

    Returns
    -------
    np.array of dimension 4 x 4
    """
    p0 = p[0]
    p1 = p[1]
    p2 = p[2]
    p3 = p[3]

    return np.array([[p0, -p1, -p2, -p3],
                     [p1,  p0,  p3, -p2],
                     [p2, -p3,  p0,  p1],
                     [p3,  p2, -p1,  p0]])


def quat_product(quat1, quat2):
    """
    Summary.

    Parameters
    ----------
    quat1 and quat2: np.array of dimension 1 x 4
        The quaternions of which we want to multiply.

    Returns
    -------
    quat_prod : np.array of dimension 1 x 4
        The multiply quaternion.
    """
    return quat_plus(quat1) @ quat2


def khi_0(p, GA_rs):
    """
        Use in the position function.

    Parameters
    ----------
    p : np.array of dimension 1 x 4
        The quaternion describing the rotation between the solid's and the
        absolute reference frame.
    GA_rs : np.array of dimension 1 x 3
        The vector representing the distance between the points G and A in the
        reference frame rs.

    Returns
    -------
    ki_0 : np.array of dimension 3 x 4
    """
    ki_0        = np.zeros((3, 4), dtype=p.dtype)
    GA_rs_comp     = zer4.copy()
    GA_rs_comp[1:] = GA_rs

    ki_0[:, 1:] = 2 * (p[1:] @ GA_rs) * I_3 - 2 * p[0] * quat_tilde(GA_rs_comp)
    return ki_0


def khi_1(p, GA_rs):
    """
        Use in both the velocity and acceleration functions.

    Parameters
    ----------
    p : np.array of dimension 1 x 4
        The quaternion describing the rotation between the solid's and the
        absolute reference frame.
    GA_rs : np.array of dimension 1 x 3
        The vector representing the distance between the points G and A in the
        reference frame rs.

    Returns
    -------
    ki_1 : np.array of dimension 3 x 4
    """
    GA_rs_comp     = np.zeros(4, dtype=GA_rs.dtype)
    GA_rs_comp[1:] = GA_rs
    GA_rs_tilde    = quat_tilde(GA_rs_comp)
    p0, pv         = p[0], p[1:]

    ki_1        = np.zeros((3, 4), dtype=p.dtype)
    if type(GA_rs[0]) == np.complex128:
        ki_1 = ki_1.astype(np.complex128)
    ki_1[:, 0]  = 4 * p0 * GA_rs - 2 * GA_rs_tilde @ pv
    ki_1[:, 1:] = 2 * np.outer(pv, GA_rs)                                   \
        + 2 * (pv @ GA_rs) * I_3 - 2 * p0 * GA_rs_tilde
    return ki_1


def khi_2(dp, GA_rs):
    """
        Intermediate value for calculations, used in the acceleration function.

    Parameters
    ----------
    dp : np.array of dimension 1 x 4
        The quaternion describing the derivate of the rotation between the
        solid's and the absolute reference frame.
    GA_rs : np.array of dimension 1 x 3
        The vector representing the distance between the points G and A in the
        reference frame rs.

    Returns
    -------
    ki_2 : np.array of dimension 3 x 4
    """
    GA_rs_comp     = zer4.copy()
    GA_rs_comp[1:] = GA_rs
    dp0, dpv       = dp[0], dp[1:]

    ki_2        = np.zeros((3, 4), dtype=dp.dtype)
    ki_2[:, 0]  = 4 * dp0 * GA_rs
    ki_2[:, 1:] = 4 * (dpv @ GA_rs) * I_3 - 4 * dp0 * quat_tilde(GA_rs_comp)
    return ki_2


def psi_v_3D(q, GA_rs):
    """
    Summary.

    Parameters
    ----------
    q : np.array of dimension 1 x 7
        The vector who contain OG_R0 and the quaternion.
    GA_rs : np.array of dimension 3 x 1 in the reference of the solid.
        The vector between the point of which we want the position and the mass
        center of ths solid he is a part of => GA.

    Returns
    -------
    Tf_v_3D : np.array of dimension 3 x 7
         That is uses in the differents interactions to calculate factors in C
         matrice.
    """
    Tf_v_3D        = np.zeros((3, 7), dtype=q.dtype)
    Tf_v_3D[:, :3] = I_3.copy()
    Tf_v_3D[:, 3:] = khi_1(q[3:], GA_rs)
    return Tf_v_3D


def psi_a_3D(dq, GA_rs):
    """
    Summary.

    Parameters
    ----------
    dq : np.array of dimension 1 x 7
        The vector who contain d(OG_R0)/dt and the derivate of the quaternion.
    GA_rs : np.array of dimension 3 x 1 in the reference of the solid.
        The vector between the point of which we want the position and the mass
        center of ths solid he is a part of => GA.

    Returns
    -------
    Tf_a_3D : np.array of dimension 3 x 7
         That is uses in the differents interactions to calculate factors in  D
         matrice.
    """
    Tf_a_3D        = np.zeros((3, 7), dtype=dq.dtype)
    Tf_a_3D[:, 3:] = khi_2(dq[3:], GA_rs)
    return Tf_a_3D


def jac_psi_a_3D(dq, GA_rs):
    """
    Summary.

    Parameters
    ----------
    dq : np.array of dimension 1 x 7
        The vector who contain d(OG_R0)/dt and the derivate of the quaternion.
    GA_rs : np.array of dimension 3 x 1 in the reference of the solid.
        The vector between the point of which we want the position and the mass
        center of ths solid he is a part of => GA.

    Returns
    -------
    Tf_a_3D : np.array of dimension 3 x 7
         That is uses in the differents interactions to calculate factors in  D
         matrice.
    """
    Tf_a_3D        = np.zeros((3, 7), dtype=dq.dtype)
    Tf_a_3D[:, 3:] = khi_1(dq[3:], GA_rs)
    return Tf_a_3D


def jac_psi_f_3D(Fext, Mext, GA_rs):
    """
    Jacobian of virtual_power function acording general state q (1 x7).

    Parameters
    ----------
    Fext : np.array of dimension 1 x 3
        The external force  applied on the solid.
    Mext : np.array dimensions 1 x 3
        the external momentum  applied on the solid.
    GA_rs : np.array of dimension 3 x 1 in the reference of the solid.
        The vector between the point of which we want the position and the mass
        center of ths solid he is a part of => GA.

    Returns
    -------
    Tf_f_3D : np.array of dimension 7 x 7
         That is uses in the differents interactions to calculate factors in  H
         matrice.
    """
    Mext_comp     = zer4.copy()
    Mext_comp[1:] = Mext

    Tf_f_3D = zer77.copy()
    Tf_f_3D[3, 3]    = 4 * GA_rs @ Fext
    Tf_f_3D[3, 4:]   = 2 * np.cross(GA_rs, Fext)
    Tf_f_3D[4:, 3]   = Tf_f_3D[3, 4:]
    Tf_f_3D[4:, 4:]  = 2 * np.outer(GA_rs, Fext) + 2 * np.outer(Fext, GA_rs)
    Tf_f_3D[3:, 3:] += 2 * quat_plus(Mext_comp)
    return Tf_f_3D


def rotation(p):
    """
    Summary.

    Parameters
    ----------
    quat : np.array of dimension 1 x 4
        The quaternion describing the rotation we want to perform.

    Returns
    -------
    np.array of dimension 3 x 3
        The rotation matrix associated with the quaternion.
    """
    return E_quat_plus(p) @ E_quat_minus(p).T / np.linalg.norm(p)**2


def d_rotation(p, dp):
    """
    Summary.

    Parameters
    ----------
    quat : np.array of dimension 1 x 4
        The quaternion describing the rotation we want to perform.

    Returns
    -------
    np.array of dimension 3 x 3
        The derivation of rotation matrix associated with the quaternion.
    """
    return 2 * E_quat_plus(p) @ E_quat_minus(dp).T / np.linalg.norm(p)**2 - \
        E_quat_plus(p) @ E_quat_minus(p).T * (2 * dp @ p / (p @ p))


def rotation_inv(mat):
    """
    Summary.

    Parameters
    ----------
    Rotation matrix : np.array of dimension 3 x 3
        The rotation matrix associated with the quaternion.

    Returns
    -------
    quat : np.array of dimension 1 x 4
        The quaternion describing the rotation we want to perform.
    """
    ones_m = np.array([[ 1,  1,  1],
                       [ 1, -1, -1],
                       [-1,  1, -1],
                       [-1, -1,  1]])
    diag_mat = np.array([mat[0, 0], mat[1, 1], mat[2, 2]])
    quats = 0.25 * (ones_m @ diag_mat + np.ones(4))
    quat    = np.array([0, 0, 0, 0], float)
    if quats[0] != 0:
        quat[0] = quats[0] ** 0.5
        quat[1] = np.sign(mat[2, 1] - mat[1, 2]) * quats[1] ** 0.5
        quat[2] = np.sign(mat[0, 2] - mat[2, 0]) * quats[2] ** 0.5
        quat[3] = np.sign(mat[1, 0] - mat[0, 1]) * quats[3] ** 0.5
    elif quats[1] != 0:
        quat[0] = np.sign(mat[2, 1] - mat[1, 2]) * quats[0] ** 0.5
        quat[1] = quats[1] ** 0.5
        quat[2] = np.sign(mat[1, 0] + mat[0, 1]) * quats[2] ** 0.5
        quat[3] = np.sign(mat[0, 2] + mat[2, 0]) * quats[3] ** 0.5
    elif quats[2] != 0:
        quat[0] = np.sign(mat[0, 2] - mat[2, 0]) * quats[0] ** 0.5
        quat[1] = np.sign(mat[1, 0] + mat[0, 1]) * quats[1] ** 0.5
        quat[2] = quats[2] ** 0.5
        quat[3] = np.sign(mat[2, 1] + mat[1, 2]) * quats[3] ** 0.5
    elif quats[3] != 0:
        quat[0] = np.sign(mat[1, 0] - mat[0, 1]) * quats[0] ** 0.5
        quat[1] = np.sign(mat[0, 2] + mat[2, 0]) * quats[1] ** 0.5
        quat[2] = np.sign(mat[2, 1] + mat[1, 2]) * quats[2] ** 0.5
        quat[3] = quats[3] ** 0.5

    return quat


def projection_inv(Rot):
    """
    Summary.

    Parameters
    ----------
    projection_inv : np.array of dimension 7 x 7
        Generate a matrix with the following properties :
        Applie the inverse rotation of Rot on the position and change the
        vectorial part of quaternion to a general coordinate np.array 7 x 1

    Returns
    -------
    Rot : np.array of dimension 3 x 3
        A Rotation matrix
    """
    M = np.zeros((7, 7), dtype=Rot.dtype)
    M[:3, :3] = Rot.T.copy()
    M[3:, 3:] = MatConj.copy()
    return M


def position(q, GA_rs):
    """
    Summary.

    Parameters
    ----------
    q : np.array of dimensions 7 x 1 containing the 7 degrees of freedom of the
        solid considered => q = np.block([[OG_r0],[p]]).
        The position of its mass center and the quaternion describing the
        rotation of the solid regarding the global reference.
    GA_rs : np.array of dimension 3 x 1 in the reference of the solid.
        The vector between the point of which we want the position and the mass
        center of ths solid he is a part of => GA.

    Returns
    -------
    np.array of dimension 3 x 1
        The position vector between the center of the global reference and the
        point of which we want the position, expressed in the global reference
        coordinates.
    """
    x = q[:3]
    p = q[3:]

    return x + khi_0(p, GA_rs) @ p + (2 * p[0]**2 - 1) * GA_rs


def velocity(q, dq, GA_rs):
    """
    Summary.

    Parameters
    ----------
    q : np.array of dimensions 7 x 1 containing the 7 degrees of freedom of the
        solid considered => q = np.block([[OG_r0],[p]]).
        The position of its mass center and the quaternion describing the
        rotation of the solid regarding the global reference.
    dq : np.array of dimensions 7 x 1
        The derivative of q
    GA_rs : np.array of dimension 3 x 1 in the reference of the solid.
        The vector between the point of which we want the position and the mass
        center of ths solid he is a part of => GA.

    Returns
    -------
    OA_point_r0 : np.array of dimension 3 x 1
        The velocity vector  at the point A expressed in the global reference
        coordinates.
    """
    return dq[:3] + khi_1(q[3:], GA_rs) @ dq[3:]


def acceleration(q, dq, d2q, GA_rs):
    """
    Summary.

    Parameters
    ----------
    q : np.array of dimensions 7 x 1 containing the 7 degrees of freedom of the
        solid considered => q = np.block([[OG_r0],[p]]).
        The position of its mass center and the quaternion describing the
        rotation of the solid regarding the global reference.
    dq : np.array of dimensions 7 x 1
        The derivative of q
    ddq : np.array of dimensions 7 x 1
        The second derivative of q
    GA_rs : np.array of dimension 3 x 1 in the reference of the solid.
        The vector between the point of which we want the position and the mass
        center of ths solid he is a part of => GA.

    Returns
    -------
    OA_point_point_r0 : np.array of dimension 3 x 1
        The acceleration vector at the point A expressed in the global
        reference coordinates.
    """
    dp  = dq[3:]
    d2x = d2q[:3]
    d2p = d2q[3:]

    return d2x + khi_1(q[3:], GA_rs) @ d2p + khi_2(dp, GA_rs) @ dp


def virtual_power(Fext, Mext, q, GA_rs):
    """
    Summary.

    Parameters
    ----------
    Fext : np.array dimensions 1 x 3
        The external force  applied on the solid.
    Mext : np.array dimensions 1 x 3
        the external momentum  applied on the solid.
    q : np.array of dimensions 7 x 1 containing the 7 degrees of freedom of the
        solid considered => q = np.block([[OG_r0],[p]]).
        The position of its mass center and the quaternion describing the
        rotation of the solid regarding the global reference.
    GA_rs : np.array of dimension 3 x 1 in the reference of the solid.
        The vector between the point of which we want the position and the mass
        center of ths solid he is a part of => GA.

    Returns
    -------
    Pext : np.array dimensions 7 x 1
        The virtual power caused by the accelerations.
    """
    Pext = np.zeros((7, ) + np.shape(Fext)[1:])
    if type(q[0]) == np.complex128:
        Pext = Pext.astype(np.complex128)

    Pext[:3] = Fext
    Pext[3:] = khi_1(q[3:], GA_rs).T @ Fext + 2 * E_quat_plus(q[3:]).T @ Mext
    return Pext


def p_derivate(p, Omega_r0):
    """
    Summary.

    Parameters
    ----------
    p : np.array of dimension 4 x 1
        The quaternion we want to derive.
    Omega_r0 :  np.array of dimensions 3 x 1
        The rotation rate vector expressed in the global reference coordinates
        (dTheta_x, dTheta_y, dTheta_z).

    Returns
    -------
    dp : np.array of dimension 4 x 1 OR quaternion
        The quaternion derived.
    """
    return 0.5 * E_quat_plus(p).T @ Omega_r0


def interpol_aug(X, Y, x):
    """
    Linear interpolation with prolongation beyond the domain defined.

    Parameters
    ----------
    X : np.array of dimension N x 1
        Array of abscissia
    Y :  np.array of dimensions N x 1
        Array of ordinate
    x :  float
        Abscissia for the interpolation
    Returns
    -------
    A float of the ordinate interpolation
    """
    if x < X[0]:
        # interpolate with the gradiant given by the first value of X and Y
        lamb = (x - X[0]) / (X[1] - X[0])
        return Y[1] * lamb + Y[0] * (1 - lamb)
    elif x > X[-1]:
        # interpolate with the gradiant given by the last value of X and Y
        lamb = (x - X[-2]) / (X[-1] - X[-2])
        return Y[-1] * lamb + Y[-2] * (1 - lamb)
    else:
        # Linear interpolation
        jnd = 0
        while X[jnd] < x:
            jnd += 1
        lamb = (x - X[jnd - 1]) / (X[jnd] - X[jnd - 1])
        return Y[jnd] * lamb + Y[jnd - 1] * (1 - lamb)


def dico_search_aug(X, Y, x):
    """
    Constant interpolation with prolongation beyond the domain defined.

    A dichotomy search is used in the domain given by X.

    Parameters
    ----------
    X : np.array of dimension N x 1
        Array of abscissia
    Y :  np.array of dimensions N x 1
        Array of ordinate
    x :  float
        Abscissia for the interpolation
    Returns
    -------
    A float of the ordinate interpolation
    """
    # interpolate with the value given by the first element Y
    if x < X[0]:
        return Y[0]
    # interpolate with the value given by the last element Y
    elif x > X[-1]:
        return Y[-1]
    else:
        # Constant interpolation
        pos = dico_search(X, x)
        return Y[pos]


def dico_search(X, x):
    """
    Dichotomy search in the domain given by X.

    Parameters
    ----------
    X : np.array of dimension N x 1
        Array of sorted values
    x :  float
        value for the interpolation
    Returns
    -------
    Index of the value closest x below it.
    """
    # Initialization of lower index, upper index and index mean
    n    = len(X)
    pos0 = 0
    pos1 = n - 1
    posm = pos1 - pos0
    # find the half area where the value is and iterate
    while posm > 1:
        posm = int(posm / 2)
        if X[pos0 + posm] > x:
            pos1 -= posm
        else:
            pos0 += posm + 2 * posm % 2
        posm = pos1 - pos0
    return pos0


def Jacobian(qi, qj, dqi, dqj, GP_rs_i, GP_rs_j, Fi, k, c, f):
    """
        It's not finished.

        Normaly it's good but missing the value of I_theta_theta and Ra_theta
        and it's untest.

    Parameters
    ----------
    qi : TYPE
        DESCRIPTION.
    qj : TYPE
        DESCRIPTION.
    dqi : TYPE
        DESCRIPTION.
    dqj : TYPE
        DESCRIPTION.
    GP_rs_i : TYPE
        DESCRIPTION.
    GP_rs_j : TYPE
        DESCRIPTION.
    Fi : TYPE
        DESCRIPTION.
    k : TYPE
        DESCRIPTION.
    c : TYPE
        DESCRIPTION.
    f : TYPE
        DESCRIPTION.

    Returns
    -------
    K : TYPE
        DESCRIPTION.
    E : TYPE
        DESCRIPTION.

    """
    # Solid i
    Tvi = psi_v_3D(qi, GP_rs_i)
    Tai = psi_a_3D(dqi, GP_rs_i)
    RaTeta_i = 0
    # Solid j
    Tvj = psi_v_3D(qj, GP_rs_j)
    Taj = psi_a_3D(dqj, GP_rs_j)
    RaTeta_j = 0
    # Intermediate values
    PiPj  = position(qj, GP_rs_j) - position(qi, GP_rs_i)
    dPiPj = velocity(qj, dqj, GP_rs_j) - velocity(qi, dqi, GP_rs_i)
    u     = PiPj / np.norm(PiPj)
    du    = dPiPj / np.norm(PiPj)
    # I_tt = block_diag(zer33,np.ones((4,4)))         # Valeur à confirmer
    I_tt = block_diag(zer33.copy(), I_4.copy())       # Valeur à confirmer
    # ii terms
    Zeta_ii  = Tvi.T @ u @ u.T @ Tvi
    Nu_ii    = Tvi.T @ u @ u.T @ Tai
    Gamma_ii = Tvi.T @ u @ du.T @ (I_3 - u @ u.T) @ Tvi
    Mu_ii    = Tvi.T / np.norm(PiPj) @ (I_3 - u @ u.T) @ Tvi
    # ij terms
    Zeta_ij  = Tvi.T @ u @ u.T @ Tvj
    Nu_ij    = Tvi.T @ u @ u.T @ Taj
    Gamma_ij = Tvi.T @ u @ du.T @ (I_3 - u @ u.T) @ Tvj
    Mu_ij   = Tvi.T / np.norm(PiPj) @ (I_3 - u @ u.T) @ Tvj
    # ji terms
    Zeta_ji  = Tvj.T @ u @ u.T @ Tvi
    Nu_ji    = Tvj.T @ u @ u.T @ Tai
    Gamma_ji = Tvj.T @ u @ du @ (I_3 - u @ u.T) @ Tvi
    Mu_ji    = Tvj.T / np.norm(PiPj) @ (I_3 - u @ u.T) @ Tvi
    # jj terms
    Zeta_jj  = Tvj.T @ u @ u.T @ Tvj
    Nu_jj    = Tvj.T @ u @ u.T @ Taj
    Gamma_jj = Tvj.T @ u @ du @ (I_3 - u @ u.T) @ Tvj
    Mu_jj    = Tvj.T / np.norm(PiPj) @ (I_3 - u @ u.T) @ Tvj

    # Matrix assembly
    Kii = -k * Zeta_ii - c * (Nu_ii + Gamma_ii)                             \
        - f @ Mu_ii + I_tt @ Fi.T @ RaTeta_i @ GP_rs_i
    Kij = k * Zeta_ij + c * (Nu_ij + Gamma_ij) + f @ Mu_ij
    Kji = k * Zeta_ji + c * (Nu_ji + Gamma_ji) + f @ Mu_ji
    Kjj = -k * Zeta_jj - c * (Nu_jj + Gamma_jj)                             \
        - f @ Mu_jj - I_tt @ Fi.T @ RaTeta_j
    K = np.block([[Kii, Kij],
                  [Kji, Kjj]])
    Eii = -c * Zeta_ii
    Eij =  c * Zeta_ij
    Eji =  c * Zeta_ji
    Ejj = -c * Zeta_jj
    E = np.block([[Eii, Eij],
                  [Eji, Ejj]])

    return K, E


def print_progress(self, t, n, print_adv="on", mode="t"):
    """
    Summary.

    Parameters
    ----------
    self : class model
        The entire model
    t : float
        The current time of the calcul
    n : int
        The number of decimals
    print_adv : str ("on" or "off")
        For doing the fonction or not
    mode : str ("t" or "%")
        To choose the mode

    Returns
    -------
    none
    """
    if print_adv != "on":
        return
    if mode == "t":
        if t < 0.9 * 10**(-n):
            self.param.tprec = 0
        if t // (10**(-n)) > self.param.tprec:
            sys.stdout.write("\r"
                             + f"Nous sommes à t = {t//(10**(-n))/(10**(n))}s")
            sys.stdout.flush()
            self.param.tprec = t // (10**(-n))
    if self.param.tf != "NULL":
        if mode == "%":
            adv = t / self.param.tf * 100
            sys.stdout.write("\r"
                             + f"Complétion du calcul : {np.round(adv, n)} %")
            sys.stdout.flush()


def save_result(result, path, file_name, new='on'):
    """
        Use to save in a binary document a result (or others classes).

    Parameters
    ----------
    result : class
        The class you want to save.
    path : str
        The path where you want to save the file.
    file_name : str
        File's name
    new : str ('on' or 'off'), optional.
        If you want only save on new document or save without security. The
        default is 'on'.

    Returns
    -------
    None.

    """
    complete_path = os.path.join(path, file_name)
    if new == 'on':
        if not os.path.exists(complete_path):
            file = open(complete_path, 'wb')
            pickle.dump(result, file)
            file.close()
            print('file successfully created')
        else:
            print('path already exists')
    if new == 'off':
        file = open(complete_path, 'wb')
        pickle.dump(result, file)
        file.close()
        if not os.path.exists(complete_path):
            print('file successfully created')
        else:
            print('file successfully update')
    return
