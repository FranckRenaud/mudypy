# -*- coding: utf-8 -*-
"""
Created on Mon Nov  6 13:11:58 2023

@author: renaudf
"""

import numpy as np

I_theta_theta = np.zeros((3, 3))
I_theta_theta[2, 2] = 1

zer2 = np.zeros(2)
zer3 = np.zeros(3)
Id2 = np.eye(2)
V_1_0 = np.array([1., 0.])


def rotation(q):
    theta = q[2]
    c = np.cos(theta)
    s = np.sin(theta)
    R = np.array([[c, s], [-s, c]])
    return R


def rotation_v(q):
    theta = q[2]
    c = np.cos(theta)
    ms = - np.sin(theta)
    R_v = np.array([[ms, c], [-c, ms]])
    return R_v


def rotation_a(q):
    theta = q[2]
    c = - np.cos(theta)
    s = np.sin(theta)
    R_a = np.array([[c, -s], [s, c]])
    return R_a


def transformation_v(q, GP_Rs):
    T_v = np.concatenate([ Id2, (rotation_v(q) @ GP_Rs)[:,np.newaxis]], axis=1 )
    return T_v


def transformation_a(q, dq, GP_Rs):
    T_a = np.concatenate([ Id2, (dq[2] * rotation_a(q) @ GP_Rs)[:,np.newaxis]], axis=1 )
    return T_a


def position(q, GP_Rs):
    R = rotation(q)
    P = q[0:2] + R @ GP_Rs
    return P


def velocity(q, dq, GP_Rs):
    dR = dq[2] * rotation_v(q)
    dP = dq[0:2] + dR @ GP_Rs
    return dP


def acceleration(q, dq, d2q, GP_Rs):
    d2R = d2q[2] * rotation_v(q) + dq[2]**2 * rotation_a(q)
    d2P = d2q[2] + d2R @ GP_Rs
    return d2P


def virtual_power(Fext=zer2, Mext=0, q=zer3, GP_Rs=zer2):
    T_v = transformation_v(q, GP_Rs)
    B = T_v.T @ Fext + np.array([0, 0, Mext])
    return B


def inspect(MyClass):
    method_list = []
    prop_list = []
    # attribute is a string representing the attribute name
    for attribute in dir(MyClass):
        # Get the attribute value
        attribute_value = getattr(MyClass, attribute)
        # Filter all dunder (__ prefix) methods
        if attribute.startswith('__') is False:
            # Check that it is callable
            if callable(attribute_value):
                method_list.append(attribute)
            else:
                prop_list.append(attribute)

    print("\nMethod list :")
    for s in method_list:
        print("- {}".format(s))

    print("\nProperty list :")
    for s in prop_list:
        print("- {}".format(s))
