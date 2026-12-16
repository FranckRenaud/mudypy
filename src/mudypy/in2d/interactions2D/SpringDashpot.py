# -*- coding: utf-8 -*-
"""
Created on Tue Jan 30 10:04:38 2024

@author: renaudf
"""
import numpy as np

from ...interaction import Interaction
from ..utils2D import zer2, position, velocity, transformation_v, \
    transformation_a, virtual_power, rotation_a, I_theta_theta, \
    deflection, load_direction


class SpringDashpot_1sFix(Interaction):
    def __init__(self, tag_S="tag_S", tag_F="tag_F", OP_R0=zer2, k=1e3, c=1, L0=0.5):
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
        self.L0 = L0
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

        # Force of the spring and the dashpot on point A
        F_BonA = force_springdash_1s(q, dq, self.GP_Rs, self.OP_R0, self.k, self.c, self.L0)

        # Matrix assembly
        matrices.B[np.ix_(self.ind_q)] += virtual_power(Fext=F_BonA, Mext=0, q=q, GP_Rs=self.GP_Rs)
        # print(F_BonA)
        # print(virtual_power(Fext=F_BonA, Mext=0, q=q, GP_Rs=self.GP_Rs))
        return matrices

    def fun_post(self):
        pass
    
    def fun_B(self, t, y):
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S
        # with B the fixed point in the galilean frame
        q = y[self.ind_q]
        dq = y[self.ind_dq]

        # Force of the spring and the dashpot on point A
        F_BonA = force_springdash_1s(q, dq, self.GP_Rs, self.OP_R0, self.k, self.c, self.L0)

        # Matrix assembly
        return virtual_power(Fext=F_BonA, Mext=0, q=q, GP_Rs=self.GP_Rs)
    
    def jac(self, t, y, matrices):
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S
        # with B the fixed point in the galilean frame
        q = y[self.ind_q]
        dq = y[self.ind_dq]

        K, C = Stiffness_Damping(q, dq, self.GP_Rs, self.OP_R0, self.k, self.c, self.L0)
        matrices.jac_q[np.ix_(self.ind_q, self.ind_q)] += K
        matrices.jac_dq[np.ix_(self.ind_q, self.ind_q)] += C
        return matrices
    
    def jac_verif(self, t, y):
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S
        # with B the fixed point in the galilean frame
        q = y[self.ind_q]
        dq = y[self.ind_dq]

        K, C = Stiffness_Damping(q, dq, self.GP_Rs, self.OP_R0, self.k, self.c, self.L0)
        return K, C


    def draw(self):
        pass

    def copy(self):
        i = SpringDashpot_1sFix()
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

class SpringDashpot_2s(Interaction):
    def __init__(self, label="SpringDashpot_2s",
                 tag_S=["tag_Sa", "tag_Sb"],
                 tag_F=["tag_Fa", "tag_Fb"],
                 k=1e3, c=1, L0=0.5):
        super().__init__()
        # Common properties
        self.label  = label  # Label of the interaction
        self.n_c    = 0      # Number of contraints equations
        self.tag_S  = tag_S  # Tags of the solids in interaction
        self.tag_F  = tag_F  # Tags of the frames in interaction
        # Specific properties
        # Constitutive law
        self.k = k
        self.c = c
        self.L0 = L0
        # Parameters of Solid A
        self.ind_q_a = []
        self.ind_dq_a = []
        self.GP_a = []
        # Parameters of Solid B
        self.ind_q_b = []
        self.ind_dq_b = []
        self.GP_b = []
        print("\nATTENTION SpringDashpot_2sFix n'est pas terminée\nBugs à prévoir\n\n")

    def _build(self, solids, param, info):
        # Solid Sa
        s_a = solids[self.tag_S[0]]
        f_a = s_a.frames[self.tag_F[0]]
        self.ind_q_a = s_a.ind_q
        self.ind_dq_a = s_a.ind_dq
        self.GP_a = f_a.position
        # Solid Sb
        s_b = solids[self.tag_S[1]]
        f_b = s_b.frames[self.tag_F[1]]
        self.ind_q_b = s_b.ind_q
        self.ind_dq_b = s_b.ind_dq
        self.GP_b = f_b.position

    def fun(self, t, y, matrices):
        # Parameters of Solid A
        q_a = y[self.ind_q_a]
        dq_a = y[self.ind_dq_a]
        GP_a = self.GP_a
        # Parameters of Solid B
        q_b = y[self.ind_q_b]
        dq_b = y[self.ind_dq_b]
        GP_b = self.GP_b

        # Force of the spring and the dashpot on point A
        F_BonA = spring_damper_force(q_a, dq_a, GP_a,
                                     q_b, dq_b, GP_b,
                                     self.k, self.c, self.L0)

        # Matrix assembly
        ind_a = np.ix_(self.ind_q_a)
        matrices.B[ind_a] += virtual_power(Fext=F_BonA, Mext=0,
                                           q=q_a, GP_Rs=GP_a)
        ind_b = np.ix_(self.ind_q_b)
        matrices.B[ind_b] += virtual_power(Fext=-F_BonA, Mext=0,
                                           q=q_b, GP_Rs=GP_b)
        return matrices
    
    def fun_B(self, t, y):
        # Parameters of Solid A
        q_a = y[self.ind_q_a]
        dq_a = y[self.ind_dq_a]
        GP_a = self.GP_a
        # Parameters of Solid B
        q_b = y[self.ind_q_b]
        dq_b = y[self.ind_dq_b]
        GP_b = self.GP_b

        # Force of the spring and the dashpot on point A
        F_BonA = spring_damper_force(q_a, dq_a, GP_a,
                                     q_b, dq_b, GP_b,
                                     self.k, self.c, self.L0)

        # Matrix assembly
        return virtual_power(Fext=F_BonA, Mext=0,
                                           q=q_a, GP_Rs=GP_a)
    
    def fun_post(self):
        pass

    def jac(self, t, y, matrices):
        print("\nATTENTION SpringDashpot_2sFix n'est pas terminée\nBugs à prévoir\n\n")

    def draw(self):
        pass

    def copy(self):
        print("\nATTENTION SpringDashpot_2sFix n'est pas terminée\nBugs à prévoir\n\n")

    def __repr__(self):
        s = super().__repr__()
        s += "\nATTENTION SpringDashpot_2sFix n'est pas terminée\nBugs à prévoir\n\n"
        return s

#Deflection of the linking point in respect to the fixed support point
def deflection_1s(q, dq, GP_Rs, OP_R0): 
    # Relative displacement
    AB = OP_R0 - position(q, GP_Rs)
    # Relative velocity
    d_AB = - velocity(q, dq, GP_Rs)
    return AB, d_AB

def force_springdash_1s(q, dq, GP_Rs, OP_R0, k, c, L0):
    # Deflection of the spring and dahspot
    AB, d_AB = deflection_1s(q, dq, GP_Rs, OP_R0)
    # Direction of the force
    u = load_direction(AB, d_AB)
    # Deflection
    Long_AB = np.linalg.norm(AB)
    delta   = Long_AB - L0
    d_delta = u @ d_AB
    # Force of the spring and the dashpot on point A
    F_BonA = ( k * delta + c * d_delta ) * u
    return F_BonA

def stiffness_damping_springdash_1s(q, dq, GP_Rs, OP_R0, k, c, L0):
    # Deflection of the spring and dahspot
    AB, d_AB = deflection_1s(q, dq, GP_Rs, OP_R0)
    # Direction of the force
    u = load_direction(AB, d_AB)
    # Deflection
    Long_AB = np.linalg.norm(AB)
    delta   = Long_AB - L0
    d_delta = u @ d_AB
    # Force
    f = ( k * delta + c * d_delta )
    F_BonA = f * u

    # Transformation matrix
    Tv = transformation_v(q, GP_Rs)
    Ta = transformation_a(q, dq, GP_Rs)

    # Some definitions
    u_perp_Tv = (np.eye(2) - np.outer(u, u)) @ Tv
    TvT_u = Tv.T @ u
    uT_Ta = u @ Ta

    # Sub-matrix
    zeta = np.outer( TvT_u, TvT_u.T )
    nu = np.outer( TvT_u, uT_Ta )
    gamma = np.outer( TvT_u, d_AB / Long_AB ) @ u_perp_Tv
    mu = Tv.T @ u_perp_Tv / Long_AB

    K = - k * zeta - c * nu - c * gamma - f * mu + I_theta_theta * (F_BonA @ rotation_a(q) @ GP_Rs)
    C = - c * zeta
    return K, C

def spring_damper_force(q_a, dq_a, GP_a,
                        q_b, dq_b, GP_b,
                        k, c, L0):
    # Deflection of the spring and dahspot
    AB, d_AB = deflection(q_a, dq_a, GP_a, q_b, dq_b, GP_b)
    # Direction of the force
    u = load_direction(AB, d_AB)
    # deflection
    Long_AB = np.linalg.norm(AB)
    delta   = Long_AB - L0
    d_delta = u @ d_AB
    # Force of the spring and the dashpot on point A
    F_BonA = ( k * delta + c * d_delta ) * u
    return F_BonA

#Function that calculates the submatrices of the jacobian for the SpringDashpot interaction between 2 solids
#En construction
def stiffness_damping_springdash_2s(q_a, dq_a, GP_a, q_b, dq_b, GP_b, k, c, L0, k_ang): 
    # Deflection of the spring and dahspot
    AB, d_AB = Deflection(q_a, dq_a, GP_a, q_b, dq_b, GP_b, k, c, L0)
    # Direction of the force
    u = Load_direction(AB, d_AB)
    # Deflection
    Long_AB = np.linalg.norm(AB)
    delta   = Long_AB - L0
    d_delta = u @ d_AB
    # Force
    f = ( k * delta + c * d_delta )
    F_BonA = f * u
    
    #Position du point A dans le repére du solide A (Ga_s)
    R_as = rotation(q_a) 
    Ga_s = R_as.T @ GP_a 

    #Angle entre le point A et le repére du solide A
    theta_A = np.arctan2(-Ga_s[1], Ga_s[0])

    #Position du point B dans le repére du solide B
    R_bs = rotation(q_b)
    Gb_s = R_bs.T @ GP_b 
    #Angle entre le point B et le repére du solide B
    theta_B = np.arctan2(-Gb_s[1], Gb_s[0])
    
    #Angle entre le point B du solide B et du point A du solide A
    theta_BonA = theta_B + q_b[2] - q_a[2] - theta_A
    
    #Couple
    C_BonA = k_ang * theta_BonA #Onde eu coloco isso?

    # Transformation matrices
    #Pour le solide A (i)
    Tv_a = transformation_v(q_a, GP_a)
    Ta_a = transformation_a(q_a, dq_a, GP_a)
    
    #Pour le solide B (j)
    Tv_b = transformation_v(q_b, GP_b)
    Ta_b = transformation_a(q_b, dq_b, GP_b)

    # Some definition
    #Pour le solide A (i)
    u_perp_Tv_a = (np.eye(2) - np.outer(u, u)) @ Tv_a
    TvT_u_a = Tv_a.T @ u
    uT_Ta_a = u @ Ta_a
    
    #Pour le solide B (j)
    u_perp_Tv_b = (np.eye(2) - np.outer(u, u)) @ Tv_b
    TvT_u_b = Tv_b.T @ u
    uT_Ta_b = u @ Ta_b

    # Sub-matrices EN CONSTRUCTION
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

    K_aa = - k * zeta_aa - c * nu_aa - c * gamma_aa - f * mu_aa + I_theta_theta * (F_BonA @ rotation_a(q_a) @ GP_a)
    C_aa = - c * zeta_aa
    
    K_ab = + k * zeta_ab + c * nu_ab + c * gamma_ab + f * mu_ab
    C_ab = + c * zeta_ab
    
    K_ba = + k * zeta_ba + c * nu_ba + c * gamma_ba + f * mu_ba
    C_ba = + c * zeta_ba
    
    K_bb = - k * zeta_bb - c * nu_bb - c * gamma_bb - f * mu_bb - I_theta_theta * (F_BonA @ rotation_a(q_b) @ GP_b)
    C_bb = - c * zeta_bb
    #return K_aa, C_aa, K_ab, C_ab, K_ba, C_ba, K_bb, C_bb
    pass
