# -*- coding: utf-8 -*-
"""
Created on Tue Jan 30 10:04:05 2024

@author: renaudf
"""

# import sys 
# print("In module products sys.path[0], __package__ ==", sys.path[0], __package__)
import numpy as np

from ...interaction import Interaction
from ..utils2D import zer2, position, rotation, velocity, transformation_v, \
        transformation_a, virtual_power, rotation_a, rotation_v, I_theta_theta, \
        deflection, load_direction


class Bushing_1sFix(Interaction):
    def __init__(self, tag_S="tag_S", tag_F="tag_F", OP_R0=zer2, k=1e4, c=1e2):
        super().__init__()
        # Number of contraints equations
        self.n_c = 0
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Position of hinge center in the galilean frame
        self.OP_R0 = OP_R0
        # Constitutive law
        self.k = k
        self.c = c
        # Parameters set by the ._build() method
        self.ind_c = []
        self.GP_Rs = []

    def _build(self, solids, param, info):
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.ind_q = s.ind_q
        self.ind_dq = s.ind_dq
        self.GP_Rs = f.position

    def fun(self, t, y, matrices):
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S
        # with B the fixed point in the galilean frame
        q = y[self.ind_q]
        dq = y[self.ind_dq]
        # Relative displacement
        AB = self.OP_R0 - position(q, self.GP_Rs)
        # Relative velocity
        d_AB = - velocity(q, dq, self.GP_Rs)
        # Force in the galilean frame
        F = self.k * AB + self.c * d_AB
        # Matrix assembly
        matrices.B[np.ix_(self.ind_q)] += virtual_power(Fext=F, Mext=0, q=q, GP_Rs=self.GP_Rs)
        # print(F)
        # print(virtual_power(F, 0, q, self.GP_Rs))
        return matrices

    def fun_post(self):
        pass

    def jac(self):
        pass

    def draw(self):
        pass

    def copy(self):
        i = Bushing_1sFix()
        i._copy(self)
        i.tag_S  = self.tag_S
        i.tag_F  = self.tag_F
        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".ind_c \t = {}\n".format(self.ind_c)
        s += ".OP_R0 \t = {}\n".format(self.OP_R0)
        s += ".GP_Rs  = {}\n".format(self.GP_Rs)
        return s

class Bushing_2s(Interaction): 
    def __init__(self, label="Bushing_2s", 
                 tag_S=["tag_Sa", "tag_Sb"], 
                 tag_F=["tag_Fa", "tag_Fb"], 
                 k_x = 1e3, k_z = 1e3, c_x = 1, c_z = 1, 
                 k_ang = 0, c_ang = 0):
        super().__init__()
        # Common properties
        self.label  = label   
        self.n_c    = 0	 #Number of contraints equations     
        self.tag_S  = tag_S   
        self.tag_F  = tag_F  
        
        # Constitutive law
        self.k_x = k_x
        self.k_z = k_z
        self.c_x  =c_x
        self.c_z = c_z
        self.k_ang = k_ang
        self.c_ang = c_ang

        # Parameters of the solids, set by the _build() method
	    #Parameters of Solid A
        self.ind_q_a = []   
        self.ind_dq_a = []  
        self.GP_a = []
        self.theta_a_L = 0
        # Parameters of Solid B
        self.ind_q_b = []
        self.ind_dq_b = []  
        self.GP_b = []
        self.theta_b_L = 0

    def _build(self, solids, param, info):
        # Solid Sa
        s_a = solids[self.tag_S[0]]     
        f_a = s_a.frames[self.tag_F[0]] 
        self.ind_q_a = s_a.ind_q        
        self.ind_dq_a = s_a.ind_dq      
        self.GP_a = f_a.position    
        self.theta_a_L = f_a.theta  
        # Solid Sb
        s_b = solids[self.tag_S[1]]     
        f_b = s_b.frames[self.tag_F[1]]
        self.ind_q_b = s_b.ind_q        
        self.ind_dq_b = s_b.ind_dq      
        self.GP_b = f_b.position    
        self.theta_b_L = f_b.theta

    def fun(self, t, y, matrices): 
        # Parameters of Solid A
        q_a = y[self.ind_q_a]   
        dq_a = y[self.ind_dq_a] 
        GP_a = self.GP_a
        theta_a_L = self.theta_a_L        
        # Parameters of Solid B
        q_b = y[self.ind_q_b]   
        dq_b = y[self.ind_dq_b] 
        GP_b = self.GP_b
        theta_b_L = self.theta_b_L

        #Couple and Efforts of B on A for constructing the generalized efforts matrices
        F_BonA = bushing_translation(q_a, dq_a, theta_a_L, GP_a, q_b, dq_b, theta_b_L, GP_b, self.k_x, self.k_z, self.c_x, self.c_z)
        C_BonA = bushing_rotation(q_a, dq_a, theta_a_L, q_b, dq_b, theta_b_L, self.k_ang, self.c_ang)
        # Matrix assembly (Generalized efforts vector)
        ind_a = np.ix_(self.ind_q_a)
        matrices.B[ind_a] += virtual_power(Fext=F_BonA, Mext= C_BonA, q=q_a, GP_Rs=GP_a)
        ind_b = np.ix_(self.ind_q_b)
        matrices.B[ind_b] += virtual_power(Fext=-F_BonA, Mext= -C_BonA, q=q_b, GP_Rs=GP_b)
        return matrices    
    
    def fun_post(self, t, y, res): #In construction 
        Nt = len(t) 
        # Parameters of Solid A
        GP_a = self.GP_a #Igual
        # Parameters of Solid B
        GP_b = self.GP_b

        res.F_BonA = np.zeros((2, Nt)) 
        for ind in range(0, Nt): 
            # Parameters of Solid A
            q_a = y[self.ind_q_a]   
            dq_a = y[self.ind_dq_a] 
            GP_a = self.GP_a
            theta_a_L = self.theta_a_L
            # Parameters of Solid B
            q_b = y[self.ind_q_b]   
            dq_b = y[self.ind_dq_b] 
            GP_b = self.GP_b
            theta_b_L = self.theta_b_L

            # Force of the spring and the dashpot on point A
            res.F_BonA[:, ind] = bushing_translation(q_a, dq_a, theta_a_L, GP_a, q_b, dq_b, theta_b_L, GP_b, self.k_x, self.k_z, self.c_x, self.c_z)
            res.C_BonA[:, ind] = bushing_rotation(q_a, dq_a, theta_a_L, q_b, dq_b, theta_b_L, self.k_ang, self.c_ang) 
        pass
        
    def jac(self, t, y, matrices):
        # Parameters of Solid A
        q_a = y[self.ind_q_a] 
        dq_a = y[self.ind_dq_a] 
        GP_a = self.GP_a
        theta_a_L = self.theta_a_L
        
        # Parameters of Solid B
        q_b = y[self.ind_q_b]   
        dq_b = y[self.ind_dq_b] 
        GP_b = self.GP_b
        theta_b_L = self.theta_b_L

        #The function that calculates K and C is not finished
        K, C = stiffness_damping_bushing_2s(q_a, dq_a, GP_a, theta_a_L, q_b, dq_b, GP_b, theta_b_L,
                                     self.k_x, self.k_z, self.c_x, self.c_z, self.k_ang, self.c_ang)
        matrices.jac_q[np.ix_(self.ind_q, self.ind_q)] += K 
        matrices.jac_dq[np.ix_(self.ind_q, self.ind_q)] += C
        #return matrices
        pass
        print("\nATTENTION Bushing_2s n'est pas terminée\nBugs à prévoir\n\n")
        
#===================================================================================================================
#Methods for testing functions

    #Method that returns the angles between the linking points' frames and the solids' frames     
    def fun_angles(self, t, y):
        # Parameters of Solid A
        q_a = y[self.ind_q_a]
        theta_a_L = self.theta_a_L
        # Parameters of Solid B
        q_b = y[self.ind_q_b]
        theta_b_L = self.theta_b_L
        return theta_a_L, theta_b_L, angles(q_a, theta_a_L, q_b, theta_b_L)
    
    #Method that returns the couple in the interaction
    def fun_couple(self, t, y):
        # Parameters of Solid A
        q_a = y[self.ind_q_a]   
        dq_a = y[self.ind_dq_a] 
        theta_a_L = self.theta_a_L
        # Parameters of Solid B
        q_b = y[self.ind_q_b]   
        dq_b = y[self.ind_dq_b] 
        theta_b_L = self.theta_b_L
        return bushing_rotation(q_a, dq_a, theta_a_L, q_b, dq_b, theta_b_L, self.k_ang, self.c_ang)
    
    #Method that returns the efforts in the interaction
    def fun_effort(self, t, y):
        # Parameters of Solid A
        q_a = y[self.ind_q_a]   
        dq_a = y[self.ind_dq_a] 
        GP_a = self.GP_a
        theta_a_L = self.theta_a_L
        # Parameters of Solid B
        q_b = y[self.ind_q_b]   
        dq_b = y[self.ind_dq_b] 
        GP_b = self.GP_b
        theta_b_L = self.theta_b_L
        
        #Force de B sur A pour construire les matrices des efforts genéralisées
        return bushing_translation(q_a, dq_a, theta_a_L, GP_a, q_b, dq_b, theta_b_L, GP_b, self.k_x, self.k_z, self.c_x, self.c_z)
    
    #Method that returns the submatrices of the Jacobian for finite differences testing
    # def jac_df(self, t, y):
    #     # Parameters of Solid A
    #     q_a = y[self.ind_q_a] 
    #     dq_a = y[self.ind_dq_a] 
    #     GP_a = self.GP_a
        
    #     # Parameters of Solid B
    #     q_b = y[self.ind_q_b]   
    #     dq_b = y[self.ind_dq_b] 
    #     GP_b = self.GP_b

    #     K, C = stiffness_damping(q_a, dq_a, GP_a, q_b, dq_b, GP_b, self.k, self.c,
    #                              self.k_ang, self.c_ang) 
    #     return K + C

    def draw(self):
        pass

    def copy(self):
        i = Bushing_1sFix()
        i._copy(self)
        i.tag_S  = self.tag_S
        i.tag_F  = self.tag_F
        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".ind_c \t = {}\n".format(self.ind_c)
        s += ".OP_R0 \t = {}\n".format(self.OP_R0)
        s += ".GP_Rs  = {}\n".format(self.GP_Rs)
        return s

def rotation_S_L(thetaL_S): #Rotation matrix from the link's frame to the solid's frame 
    theta = thetaL_S
    c = np.cos(theta)
    s = np.sin(theta)
    R = np.array([[c, -s], [s, c]])
    return R.T #Transposing this matrix gives the matrix that passes from the solid's frame to linking point's frame.

def rotationv_S_L(thetaL_S): #Derivative of the transposed of rotation_S_L
    theta = thetaL_S
    dtheta = 0 #When theta is a constant
    c = np.cos(theta)
    ms = - np.sin(theta)
    Rv = np.array([[ms, c],[-c, ms]])
    return (dtheta * Rv)

def angles(q_a, theta_a_L, q_b, theta_b_L):
    theta_BonA = theta_b_L + q_b[2] - theta_a_L - q_a[2]
    return theta_BonA
    
#Couple
def bushing_rotation(q_a, dq_a, theta_a_L, q_b, dq_b, theta_b_L, k_ang, c_ang):
    #Angle between the two points of the interaction
    theta_BonA = angles(q_a, theta_a_L, q_b, theta_b_L)
    C_BonA = k_ang * theta_BonA + c_ang * (dq_b[2] - dq_a[2])
    return C_BonA

#Force
def bushing_translation(q_a, dq_a, theta_a_L, GP_a, q_b, dq_b, theta_b_L, GP_b, k_x, k_z, c_x, c_z):
    AB, d_AB = deflection(q_a, dq_a, GP_a, q_b, dq_b, GP_b)
    AB_Ra = rotation_S_L(theta_a_L) @ rotation(q_a).T @ AB
    dAB_Ra = (((rotationv_S_L(theta_a_L) @ rotation(q_a).T + rotation_S_L(theta_a_L) @ (dq_a[2] * rotation_v(q_a).T)) @ AB) + (rotation_S_L(theta_a_L) @ (rotation(q_a).T @ d_AB)))   
    F_Ra = np.array([0., 0.])
    F_Ra[0] = k_x * AB_Ra[0] + c_x * dAB_Ra[0]
    F_Ra[1] = k_z * AB_Ra[1] + c_z * dAB_Ra[1]
    F_Ro = (F_Ra @ rotation_S_L(theta_a_L).T) @ rotation(q_a)
    return F_Ro
    
def stiffness_damping_bushing_2s(q_a, dq_a, GP_a, theta_a_L, q_b, dq_b, GP_b,
                                 theta_b_L, k_x, k_z, c_x, c_z, k_ang, c_ang): 
    # Deflection of the bushing
    AB, d_AB = deflection(q_a, dq_a, GP_a, q_b, dq_b, GP_b)
    Long_AB = np.linalg.norm(AB)
    # Direction of the force
    u = load_direction(AB, d_AB)
    l = Long_AB
    dl = u @ d_AB
    AB_Ra = rotation_S_L(theta_a_L) @ rotation(q_a).T @ AB
    dAB_Ra = ((rotationv_S_L(theta_a_L) @ rotation(q_a) + rotation_S_L(theta_a_L) @ rotation_v(q_a))
              @ AB) + ((rotation_S_L(theta_a_L) @ rotation(q_a)) @ d_AB)    
    F_Ra = np.array([0., 0.])
    F_Ra[0] = k_x * AB_Ra[0] + c_x * dAB_Ra[0]
    F_Ra[1] = k_z * AB_Ra[1] + c_z * dAB_Ra[1]
    F_Ro = F_Ra @ (rotation_S_L(theta_a_L) @ rotation(q_a)).T    
#=====================================================================
    #Angle entre le point B du solide B et du point A du solide A
    theta_BonA = theta_b_L + q_b[2] - theta_a_L - q_a[2]
    
    #Couple
    C_BonA = k_ang * theta_BonA + c_ang * (dq_b[2] - dq_a[2])
    
    d_C = np.array([0., 0., 1.])
#=====================================================================
    # Transformation matrices
    #For solid A
    Tv_a = transformation_v(q_a, GP_a)
    Ta_a = transformation_a(q_a, dq_a, GP_a)
    
    #For solid B
    Tv_b = transformation_v(q_b, GP_b)
    Ta_b = transformation_a(q_b, dq_b, GP_b)
#=====================================================================
    #For solid A 
    u_perp_Tv_a = (np.eye(2) - np.outer(u, u)) @ Tv_a
    TvT_u_a = Tv_a.T @ u
    uT_Ta_a = u @ Ta_a
    
    #For solid B 
    u_perp_Tv_b = (np.eye(2) - np.outer(u, u)) @ Tv_b
    TvT_u_b = Tv_b.T @ u
    uT_Ta_b = u @ Ta_b

    # Sub-matrices 
    zeta_aa = np.outer( TvT_u_a, TvT_u_a.T )
    nu_aa = np.outer( TvT_u_a, uT_Ta_a )
    gamma_aa = np.outer( TvT_u_a, d_AB / Long_AB ) @ u_perp_Tv_a
    mu_aa = Tv_a.T @ u_perp_Tv_a / Long_AB
    
    zeta_ab = np.outer( TvT_u_a, TvT_u_b.T )
    nu_ab = np.outer( TvT_u_a, uT_Ta_b )
    gamma_ab = np.outer( TvT_u_a, d_AB / Long_AB ) @ u_perp_Tv_b
    mu_ab = Tv_a.T @ u_perp_Tv_b / Long_AB
    
    zeta_ba = np.outer( TvT_u_b, TvT_u_a.T )
    nu_ba = np.outer( TvT_u_b, uT_Ta_a )
    gamma_ba = np.outer( TvT_u_b, d_AB / Long_AB ) @ u_perp_Tv_a
    mu_ba = Tv_b.T @ u_perp_Tv_a / Long_AB
    
    zeta_bb = np.outer( TvT_u_b, TvT_u_b.T )
    nu_bb = np.outer( TvT_u_b, uT_Ta_b )
    gamma_bb = np.outer( TvT_u_b, d_AB / Long_AB ) @ u_perp_Tv_b
    mu_bb = Tv_b.T @ u_perp_Tv_b / Long_AB
#======================================================================
    #In construction
    K_aa = (- k * zeta_aa - c * nu_aa - c * gamma_aa
            - f * mu_aa + I_theta_theta * (F_BonA @ rotation_a(q_a) @ GP_a) - k_ang * d_C) 
    C_aa = - c * zeta_aa - c_ang * d_C
    
    K_ab = + k * zeta_ab + c * nu_ab + c * gamma_ab + f * mu_ab + k_ang * d_C
    C_ab = + c * zeta_ab + c_ang * d_C
    
    K_ba = + k * zeta_ba + c * nu_ba + c * gamma_ba + f * mu_ba - k_ang * d_C
    C_ba = + c * zeta_ba - c_ang * d_C
    
    K_bb = (- k * zeta_bb - c * nu_bb - c * gamma_bb 
            - f * mu_bb - I_theta_theta * (F_BonA @ rotation_a(q_b) @ GP_b) + k_ang * d_C)
    C_bb = - c * zeta_bb + c_ang * d_C
    
    #Building the stiffness and dampening matrices
    K = np.block([[K_aa, K_ab], [K_ba, K_bb]])
    C = np.block([[C_aa, C_ab], [C_ba, C_bb]])
    
    #return K, C
    pass