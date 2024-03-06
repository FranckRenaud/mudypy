# -*- coding: utf-8 -*-
"""
Created on Mon Nov  6 13:11:58 2023

@author: renaudf
"""
import os
import pickle
import sys
import numpy as np
from scipy.linalg import block_diag
pi = np.pi
I_3 = np.eye(3)
I_4 = np.eye(4)
zer3 = np.zeros(3)
zer33 = np.zeros((3,3))
zer4 = np.zeros(4)
zer7 = np.zeros(7)
zer77 = np.zeros((7,7))
zer8 = np.zeros(8)
zer88 = np.zeros((8,8))
q_id = np.array([1, 0, 0, 0])
#### Functions


        # Matrixes useful for calculations
def quat_tilde(p):
    """
    Parameters
    ----------
    p : np.array of dimension 1 x 4
        a quaternion
    Returns
    -------
    p_tilde : np.array of dimension 3 x 3
    """
    p_tilde = np.array([
        [     0, -p[3],  p[2] ],
        [  p[3],     0, -p[1] ],
        [ -p[2],  p[1],     0 ]
        ], float)
    return p_tilde

def E_quat_plus(p):
    """
    Parameters
    ----------
    p : np.array of dimension 1 x 4
        a quaternion
    Returns
    -------
     np.array of dimension 4 x 3
    """
    ret = np.array([ [ -p[1],  p[0], -p[3],  p[2] ],
                     [ -p[2],  p[3],  p[0], -p[1] ],
                     [ -p[3], -p[2],  p[1],  p[0] ] ])
    return ret

def E_quat_minus(p):
    """
    Parameters
    ----------
    p : np.array of dimension 1 x 4
        a quaternion
    Returns
    -------
     np.array of dimension 3 x 4
    """
    ret = np.array([[-p[1],  p[0],  p[3], -p[2]],
                    [-p[2], -p[3],  p[0],  p[1]],
                    [-p[3],  p[2], -p[1],  p[0]]])
    return ret

def quat_plus(p):
    """
    Parameters
    ----------
    p : np.array of dimension 1 x 4
        a quaternion
    Returns
    -------
     np.array of dimension 4 x 4
    """
    return np.block([ p[0:].reshape(4,1) , E_quat_minus(p).T])

def quat_minus(p):
    """
    Parameters
    ----------
    p : np.array of dimension 1 x 4
        a quaternion
    Returns
    -------
     np.array of dimension 4 x 4
    """
    return np.block([ p[0:].reshape(4,1) , E_quat_plus(p).T])


def khi_0(p, GA_rs):
    """
        Intermediate value for calculations, used in the position function
    Parameters
    ----------
    p : np.array of dimension 1 x 4
        The quaternion describing the rotation between the solid's and the absolute reference frame
    GA_rs : np.array of dimension 1 x 3
        The vector representing the distance between the points G and A in the reference frame rs
    Returns
    -------
    ki_0 : np.array of dimension 3 x 4
    """
    GA_rs_comp = np.array([0, GA_rs[0], GA_rs[1], GA_rs[2]])
    ki_0 = np.block([np.zeros((3,1)) , 2 * p[1:] @ GA_rs * I_3 - 2 * p[0] * quat_tilde(GA_rs_comp)])
    return ki_0

def khi_1(p, GA_rs):
    """
        Intermediate value for calculations, used in both the velocity and acceleration functions
    Parameters
    ----------
    p : np.array of dimension 1 x 4
        The quaternion describing the rotation between the solid's and the absolute reference frame
    GA_rs : np.array of dimension 1 x 3
        The vector representing the distance between the points G and A in the reference frame rs
    Returns
    -------
    ki_1 : np.array of dimension 3 x 4
    """
    GA_rs_comp = np.array([0, GA_rs[0], GA_rs[1], GA_rs[2]])
    GA_rs_tilde = quat_tilde(GA_rs_comp)
    ki_1 = np.block([(4 * p[0] * GA_rs - 2 * GA_rs_tilde @ p[1:]).reshape(3,1) ,
           2*np.outer(p[1:],GA_rs) + 2 * p[1:] @ GA_rs * I_3 - 2 * p[0] * GA_rs_tilde])
    return ki_1

def khi_2(dp , GA_rs):
    """
    Intermediate value for calculations, used in the acceleration function

    Parameters
    ----------
    dp : np.array of dimension 1 x 4
        The quaternion describing the derivate of the rotation between the solid's and the absolute reference frame
    GA_rs : np.array of dimension 1 x 3
        The vector representing the distance between the points G and A in the reference frame rs
    Returns
    -------
    ki_2 : np.array of dimension 3 x 4
    """
    GA_rs_comp = np.array([0, GA_rs[0], GA_rs[1], GA_rs[2]])
    ki_2 = np.block([(4 * dp[0] * GA_rs).reshape(3,1) ,
                     4 * dp[1:] @ GA_rs * I_3 - 4 * dp[0] * quat_tilde(GA_rs_comp)])
    return ki_2

def transformation_v_3D(q , GA_rs):
    """
    Parameters
    ----------
    q : np.array of dimension 1 x 7
        the vector who contain OG_R0 and the quaternion
    GA_rs : np.array of dimension 3 x 1 in the reference of the solid
        The vector between the point of which we want the position and the mass center of ths solid he is a part of => GA
    Returns
    -------
     np.array of dimension 3 x 7
     that is uses in the differents interactions to calculate factors in C matrice
    """
    ki_1 = khi_1(q[3:], GA_rs)
    return np.block([I_3 , ki_1])

def transformation_a_3D(dq , GA_rs):
    """
    Parameters
    ----------
    dq : np.array of dimension 1 x 7
        the vector who contain d(OG_R0)/dt and the derivate of the quaternion
    GA_rs : np.array of dimension 3 x 1 in the reference of the solid
        The vector between the point of which we want the position and the mass center of ths solid he is a part of => GA
    Returns
    -------
     np.array of dimension 3 x 7
     that is uses in the differents interactions to calculate factors in  D matrice
    """
    ki_2 = khi_2(dq[3:], GA_rs)
    return np.block([np.zeros((3,3)) , ki_2])


def rotation(p):
    """
    Parameters
    ----------
    quat : np.array of dimension 1 x 4
        The quaternion describing the rotation we want to perform
    Returns
    -------
    Rotation matrix : np.array of dimension 3 x 3
        The rotation matrix associated with the quaternion
    """
    return E_quat_plus(p) @ E_quat_minus(p).T / np.linalg.norm(p)**2

def rotation_inv(mat):
    """
    Parameters
    ----------
    Rotation matrix : np.array of dimension 3 x 3
        The rotation matrix associated with the quaternion
    Returns
    -------
    quat : np.array of dimension 1 x 4
        The quaternion describing the rotation we want to perform
    """
    ones_m = np.array([[ 1,  1,  1],
                     [ 1, -1, -1],
                     [-1,  1, -1],
                     [-1, -1,  1]])
    diag_mat = np.array([mat[0,0], mat[1,1], mat[2,2]])
    quats = 0.25 * (ones_m @ diag_mat + np.ones((1,4)))
    quat=np.array([0,0,0,0],float)
    quat[0] = quats[0][0] ** 0.5
    quat[1] = np.sign(mat[2,1] - mat[1,2]) * quats[0][1] ** 0.5
    quat[2] = np.sign(mat[0,2] - mat[2,0]) * quats[0][2] ** 0.5
    quat[3] = np.sign(mat[1,0] - mat[0,1]) * quats[0][3] ** 0.5
    return quat

def position(q , GA_rs):
    """
    Parameters
    ----------
    q : np.array of dimensions 7x1 containing the 7 degrees of freedom of the solid considered => q = np.block([[OG_r0],[p]])
        The position of its mass center and the quaternion describing the rotation of the solid regarding the global reference
    GA_rs : np.array of dimension 3 x 1 in the reference of the solid
        The vector between the point of which we want the position and the mass center of ths solid he is a part of => GA
    Returns
    -------
    OA_r0 : np.array of dimension 3 x 1
        The position vector between the center of the global reference and the point of which we want the position, expressed in the global reference coordinates
    """

    ki_0 = khi_0(q[3:],GA_rs)
    OA_r0 = (np.block([I_3 , ki_0]) @ q) + (2 * q[3]**2 - 1) * GA_rs
    return OA_r0

def velocity(q, dq , GA_rs):
    """
    Parameters
    ----------
    q : np.array of dimensions 7 x 1 containing the 7 degrees of freedom of the solid considered => q = np.block([[OG_r0],[p]])
        The position of its mass center and the quaternion describing the rotation of the solid regarding the global reference
    dq : np.array of dimensions 7 x 1
        The derivative of q
    GA_rs : np.array of dimension 3 x 1 in the reference of the solid
        The vector between the point of which we want the position and the mass center of ths solid he is a part of => GA
    Returns
    -------
    OA_point_r0 : np.array of dimension 3 x 1
        The velocity vector  at the point A expressed in the global reference coordinates
    """
    ki_1 = khi_1(q[3:],GA_rs)
    OA_point_r0 = np.block([I_3 , ki_1]) @ dq
    return OA_point_r0

def acceleration(q, dq, ddq, GA_rs):
    """
    Parameters
    ----------
    q : np.array of dimensions 7x1 containing the 7 degrees of freedom of the solid considered => q = np.block([[OG_r0],[p]])
        The position of its mass center and the quaternion describing the rotation of the solid regarding the global reference
    dq : np.array of dimensions 7 x 1
        The derivative of q
    ddq : np.array of dimensions 7 x 1
        The second derivative of q
    GA_rs : np.array of dimension 3 x 1 in the reference of the solid
        The vector between the point of which we want the position and the mass center of ths solid he is a part of => GA
    Returns
    -------
    OA_point_point_r0 : np.array of dimension 3 x 1
        The acceleration vector at the point A expressed in the global reference coordinates
    """
    ki_1 = khi_1(q[3:],GA_rs)
    ki_2 = khi_2(dq[3:],GA_rs)
    OA_point_point_r0 = np.block([I_3 , ki_1]) @ ddq + np.block([np.zeros((3,3)) , ki_2]) @ dq
    return OA_point_point_r0

def quat_conjugate(quat):
    """
    Parameters
    ----------
    quat : np.array of dimension 1 x 4
        The quaternion of which we want the conjugate.
    Returns
    -------
    conjugate : np.array of dimension 1 x 4
        The conjugate quaternion.
    """
    return np.block([quat[0] , -quat[1:]])

def quat_product(quat1, quat2):
    """
    Parameters
    ----------
    quat1 and quat2: np.array of dimension 1 x 4
        The quaternions of which we want to multiply
    Returns
    -------
    quat_prod : np.array of dimension 1 x 4
        The multiply quaternion.
    """
    return quat_plus(quat1) @ quat2

def virtual_power(Fext, Mext, q, GA_rs):
    """
        Parameters
    ----------
    Fext : np.array dimensions 1x3
        the external force  applied on the solid
    Mext : np.array dimensions 1x3
        the external momentum  applied on the solid
    q : np.array of dimensions 7x1 containing the 7 degrees of freedom of the solid considered => q = np.block([[OG_r0],[p]])
        The position of its mass center and the quaternion describing the rotation of the solid regarding the global reference
    GA_rs : np.array of dimension 3 x 1 in the reference of the solid
        The vector between the point of which we want the position and the mass center of ths solid he is a part of => GA
    Returns
    -------
    Astar : float
        The virtual power caused by the accelerations
    """
    ki1 = khi_1(q[3:],GA_rs)
    Pext = np.zeros(7)

    Pext[:3] = Fext
    Pext[3:] = ki1.T @ Fext + 2 * E_quat_plus(q[3:]).T @ Mext
    return Pext

def p_derivate(p, Omega_r0):
    """
    Parameters
    ----------
    p : np.array of dimension 4 x 1
        The quaternion we want to derive
    Omega_r0 :  np.array of dimensions 3 x 1
        The rotation rate vector expressed in the global reference coordinates (dTheta_x, dTheta_y, dTheta_z)
    Returns
    -------
    dp : np.array of dimension 4 x 1 OR quaternion
        The quaternion derived
    """

    return 0.5 * E_quat_plus(p).T @ Omega_r0

def Jacobian(qi, qj, dqi, dqj, GP_rs_i, GP_rs_j, Fi, k, c, f):
    """
    it's not finished
    normaly it's good but missing the value of I_theta_theta and Ra_theta and it's untest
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
    Tvi = transformation_v_3D(qi, GP_rs_i)
    Tai = transformation_a_3D(dqi, GP_rs_i)
    RaTeta_i = 0
        # Solid j
    Tvj = transformation_v_3D(qj, GP_rs_j)
    Taj = transformation_a_3D(dqj, GP_rs_j)
    RaTeta_j = 0
        # Intermediate values
    PiPj = position(qj,GP_rs_j) - position(qi,GP_rs_i)
    dPiPj= velocity(qj, dqj, GP_rs_j) - velocity(qi, dqi, GP_rs_i)
    u = PiPj / np.norm(PiPj)
    du= dPiPj / np.norm(PiPj)
    #I_tt = block_diag(zer33,np.ones((4,4)))         ## Valeur à confirmer
    I_tt = block_diag(zer33,I_4)                     ## Valeur à confirmer
        # ii terms
    Zeta_ii = Tvi.T @ u @ u.T @ Tvi
    Nu_ii   = Tvi.T @ u @ u.T @ Tai
    Gamma_ii= Tvi.T @ u @ du.T @ (I_3 - u @ u.T) @ Tvi
    Mu_ii   = Tvi.T/np.norm(PiPj) @ (I_3 - u @ u.T) @ Tvi
        # ij terms
    Zeta_ij = Tvi.T @ u @ u.T @ Tvj
    Nu_ij   = Tvi.T @ u @ u.T @ Taj
    Gamma_ij= Tvi.T @ u @ du.T @ (I_3 - u @ u.T) @ Tvj
    Mu_ij   = Tvi.T/np.norm(PiPj) @ (I_3 - u @ u.T) @ Tvj
        # ji terms
    Zeta_ji = Tvj.T @ u @u.T @ Tvi
    Nu_ji   = Tvj.T @ u @ u.T @ Tai
    Gamma_ji= Tvj.T @ u @ du @ (I_3 - u @ u.T) @ Tvi
    Mu_ji   = Tvj.T/np.norm(PiPj) @ (I_3 - u @u.T) @ Tvi
        # jj terms
    Zeta_jj = Tvj.T @ u @ u.T @ Tvj
    Nu_jj   = Tvj.T @ u @ u.T @ Taj
    Gamma_jj= Tvj.T @ u @ du @ (I_3 - u @ u.T) @ Tvj
    Mu_jj   = Tvj.T/np.norm(PiPj) @ (I_3 - u @ u.T) @ Tvj

        # Matrix assembly
    Kii = -k*Zeta_ii - c*(Nu_ii + Gamma_ii) - f @ Mu_ii + I_tt @ Fi.T @ RaTeta_i @ GP_rs_i
    Kij =  k*Zeta_ij + c*(Nu_ij + Gamma_ij) + f @ Mu_ij
    Kji =  k*Zeta_ji + c*(Nu_ji + Gamma_ji) + f @ Mu_ji
    Kjj = -k*Zeta_jj - c*(Nu_jj + Gamma_jj) - f @ Mu_jj - I_tt @ Fi.T @ RaTeta_j
    K = np.block([[Kii,Kij],
                 [Kji,Kjj]])
    Eii = -c*Zeta_ii
    Eij =  c*Zeta_ij
    Eji =  c*Zeta_ji
    Ejj = -c*Zeta_jj
    E = np.block([[Eii,Eij],
                 [Eji,Ejj]])


    return K,E

def print_progress(self, t, n, print_adv="on", mode="t"):
    """
    Parameters
    ----------
    self : class model
        the entire model
    t : float
        the current time of the calcul
    n : int
        the number of decimals
    print_adv : str ("on" or "off")
        for doing the fonction or not
    mode : str ("t" or "%")
        to choose the mode
   Returns
    -------
    none
    """

    if print_adv != "on" :
        return
    if mode == "t":
        if t < 0.9*10**(-n):
            self.param.tprec = 0
        if t//(10**(-n)) > self.param.tprec :
            sys.stdout.write("\r" + f"Nous sommes à t = {t//(10**(-n))/(10**(n))}s ")
            sys.stdout.flush()
            self.param.tprec = t//(10**(-n))
    if self.param.tf != "NULL" :
        if mode == "%" :
            adv = t/self.param.tf*100
            sys.stdout.write("\r" + f"Complétion du calcul : {np.round(adv,n)} %   ")
            sys.stdout.flush()


def save_result(result, path, file_name, new='on'):
    """

    use to save in a binary document a result (or others classes)
    Parameters
    ----------
    result : class
        the class you want to save
    path : str
        the path where you want to save the file
    file_name : str
        file's name
    new : str ('on' or 'off'), optional
        if you want only save on new document or save without security. The default is 'on'.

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
