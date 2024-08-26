# -*- coding: utf-8 -*-
"""
Created on Wed Mar 15 16:44:00 2024

@author: debarbouillea
"""
import numpy as np
import os
import pickle
import importlib
import multicorps.multibody3D as mc
importlib.reload(mc)


class Matrices:
    def copy(self):
        new = Matrices()
        for attribute, value in self.__dict__.items():
            setattr(new, attribute, value.copy())
        return new

def Calcul_Jac(Results_py, Tags):
    Bool = dict()
    for x in Results_py:
        Bool[x] = dict()
        model = Results_py[x]

        N_sol = len(model.q)
        N_etat = np.size(model.q[list(model.q.keys())[0]], 0)
        y = np.random.randn(2 * N_sol * N_etat)
        z = y.copy()
        z = z.astype(np.complex_)
        t = 0
        epsi = 10**(-100)

        if (Tags[x][0] != "Bush") and (Tags[x][0] != "BushNL"):
            Bool[x]['G'] = dict()
            Bool[x]['H'] = dict()
            Bool[x]['I'] = dict()
            ddl_locked = Tags[x][1] + (int(x[0])-1)*6

            Y = np.random.randn(N_sol * N_etat)
            lamb = np.random.randn(ddl_locked)

            model._matrices = Matrices()
            model._matrices.C = np.zeros((ddl_locked, N_sol * N_etat))
            model._matrices.D = np.zeros(ddl_locked)
            model._matrices.G = np.zeros((N_sol * N_etat, 2 * N_sol * N_etat))
            model._matrices.H = np.zeros((ddl_locked, 2 * N_sol * N_etat))
            model._matrices.I = np.zeros((ddl_locked, 2 * N_sol * N_etat))
            model._matrices.Y = Y
            model._matrices.Lambda = lamb

            mat1 = model._matrices.copy()
            mat1 = model.interactions[Tags[x][0] + x[0] + "1"].jac(t, y, mat1)
            xg1 = mat1.G.copy()
            xh1 = mat1.H.copy()
            xi1 = mat1.I.copy()

            mat2 = model._matrices.copy()
            mat2.C = mat2.C.astype(np.complex_)
            mat2.D = mat2.D.astype(np.complex_)

            for ind in range(z.size):
                zi = z.copy()
                zi[ind] = zi[ind] + epsi * 1j
                mat2.C = mat2.C * 0
                mat2.D = mat2.D * 0
                val = model.interactions[Tags[x][0] + x[0]  + "1"].fun(t, zi, mat2)
                mat2.G[:, ind] = (val.C.T @ lamb).imag / epsi
                mat2.H[:, ind] = (val.C @ Y).imag / epsi
                mat2.I[:, ind] = val.D.imag / epsi

            xg2 = mat2.G
            xh2 = mat2.H
            xi2 = mat2.I
            Bool[x]['G']["Diff"] = np.abs(np.divide(xg1 - xg2,xg2+(xg2==0))) < 10**(-10)
            Bool[x]['H']["Diff"] = np.abs(np.divide(xh1 - xh2,xh2+(xh2==0))) < 10**(-10)
            Bool[x]['I']["Diff"] = np.abs(np.divide(xi1 - xi2,xi2+(xi2==0))) < 10**(-10)
            Bool[x]['G']["Jac"] = xg1
            Bool[x]['H']["Jac"] = xh1
            Bool[x]['I']["Jac"] = xi1
            Bool[x]['G']["Num"] = xg2
            Bool[x]['H']["Num"] = xh2
            Bool[x]['I']["Num"] = xi2
            Bool[x]['G']['Valide'] = np.sum(Bool[x]['G']["Diff"]==False)==0
            Bool[x]['H']['Valide'] = np.sum(Bool[x]['H']["Diff"]==False)==0
            Bool[x]['I']['Valide'] = np.sum(Bool[x]['I']["Diff"]==False)==0
            Bool[x]['Valide'] = Bool[x]['G']['Valide'] * Bool[x]['G']['Valide'] * Bool[x]['G']['Valide']
        else:
            tag = Tags[x][0] + x[0]  + "2"
            Bool[x]['F'] = dict()

            model._matrices = Matrices()
            model._matrices.B = np.zeros( N_sol * N_etat)
            model._matrices.F = np.zeros((N_sol * N_etat, 2 * N_sol * N_etat))

            mat1 = model._matrices.copy()
            mat1 = model.interactions[tag].jac(t, y, mat1)
            xf1 = mat1.F.copy()

            mat2 = model._matrices.copy()
            mat2.B = mat2.B.astype(np.complex_)

            for ind in range(z.size):
                zi = z.copy()
                zi[ind] = zi[ind] + epsi * 1j
                mat2.B = mat2.B * 0
                val = model.interactions[tag].fun(t, zi, mat2)
                mat2.F[:, ind] = (val.B).imag / epsi

            xf2 = mat2.F
            Bool[x]['F']["Diff"] = np.abs(np.divide(xf1 - xf2,xf2+(xf2==0))) < 10**(-10)
            Bool[x]['F']["Jac"] = xf1
            Bool[x]['F']["Num"] = xf2
            Bool[x]['F']['Valide'] = np.sum(Bool[x]['F']["Diff"]==False)==0
            Bool[x]['Valide'] = Bool[x]['F']['Valide']

    s = True
    for x in Bool: s *= Bool[x]['Valide']
    Bool['Valide'] = s
    return Bool

#file_path    = os.path.abspath("Result_sim_py.bin")
dir_path = "C:\\Users\\debarbouillea\\OneDrive - Supmeca\\Post-Doc\\02 - Code\\Multicorps\\Validation\\"
file_path = dir_path + "Cas_test_py_Adams.bin"
f = open(file_path, "rb")
Results_py = pickle.load(f)
Tags = pickle.load(f)
f.close()
Results_py['1 Solide - Full Bushing : Bush'].interactions['Bush12'].k = 2
Results_py['2 Solide - Full Bushing : Bush'].interactions['Bush22'].k = 2
Results_py['1 Solide - Full Bushing : Bush'].interactions['Bush12'].kx_F = np.array([-1.2,1.2])
Results_py['1 Solide - Full Bushing : Bush'].interactions['Bush12'].ky_F = np.array([-1.2,1.2])
Results_py['1 Solide - Full Bushing : Bush'].interactions['Bush12'].kz_F = np.array([-1.2,1.2])
Results_py['1 Solide - Full Bushing : Bush'].interactions['Bush12'].kx_dF = np.array([1.2])
Results_py['1 Solide - Full Bushing : Bush'].interactions['Bush12'].ky_dF = np.array([1.2])
Results_py['1 Solide - Full Bushing : Bush'].interactions['Bush12'].kz_dF = np.array([1.2])
Results_py['2 Solide - Full Bushing : Bush'].interactions['Bush22'].kx_F = np.array([-1.2,1.2])
Results_py['2 Solide - Full Bushing : Bush'].interactions['Bush22'].ky_F = np.array([-1.2,1.2])
Results_py['2 Solide - Full Bushing : Bush'].interactions['Bush22'].kz_F = np.array([-1.2,1.2])
Results_py['2 Solide - Full Bushing : Bush'].interactions['Bush22'].kx_dF = np.array([1.2])
Results_py['2 Solide - Full Bushing : Bush'].interactions['Bush22'].ky_dF = np.array([1.2])
Results_py['2 Solide - Full Bushing : Bush'].interactions['Bush22'].kz_dF = np.array([1.2])
Results_py['1 Solide - Full Bushing : BushNL'].interactions['BushNL12'].kx_F = np.array([-1.2,1.2])
Results_py['1 Solide - Full Bushing : BushNL'].interactions['BushNL12'].ky_F = np.array([-1.2,1.2])
Results_py['1 Solide - Full Bushing : BushNL'].interactions['BushNL12'].kz_F = np.array([-1.2,1.2])
Results_py['1 Solide - Full Bushing : BushNL'].interactions['BushNL12'].kx_dF = np.array([1.2])
Results_py['1 Solide - Full Bushing : BushNL'].interactions['BushNL12'].ky_dF = np.array([1.2])
Results_py['1 Solide - Full Bushing : BushNL'].interactions['BushNL12'].kz_dF = np.array([1.2])
Results_py['2 Solide - Full Bushing : BushNL'].interactions['BushNL22'].kx_F = np.array([-1.2,1.2])
Results_py['2 Solide - Full Bushing : BushNL'].interactions['BushNL22'].ky_F = np.array([-1.2,1.2])
Results_py['2 Solide - Full Bushing : BushNL'].interactions['BushNL22'].kz_F = np.array([-1.2,1.2])
Results_py['2 Solide - Full Bushing : BushNL'].interactions['BushNL22'].kx_dF = np.array([1.2])
Results_py['2 Solide - Full Bushing : BushNL'].interactions['BushNL22'].ky_dF = np.array([1.2])
Results_py['2 Solide - Full Bushing : BushNL'].interactions['BushNL22'].kz_dF = np.array([1.2])
Bool = Calcul_Jac(Results_py, Tags)
