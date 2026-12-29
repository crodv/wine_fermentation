# -*- coding: utf-8 -*-
"""
Created on Wed May 15 15:43:08 2024

@author: rluna
"""

# %% import the libraries
from casadi import*
import numpy as np
import matplotlib.pyplot as plt
from post_regression_analysis import sensitivity_analysis, identifiability,\
    significance
# %% model declaration
def solid_substrate_bioreactor(x,p):
    # states
    X = x[0]
    U = x[1]
    Ni = x[2]
    
    # fixed parameters
    mu_m = 0.21
    kd = 0.02655
    kk = 0.13377/1000
    m_co2 = 0.132158502
    m_o2 = 0.05448394856386
    kp = 0.001591591
       
    # fitting parameters
    yxni    = p[0]
    kn      = p[1]
    yxco2   = p[2]
    yxo2    = p[3]
    betam   = p[4]
    ki      = p[5]
    yxs     = p[6]
    ms      = p[7]
    
    # constitutive equations
    mu = mu_m*Ni/(Ni+kn)
    beta = betam/(1+ki*Ni)    
        
    # differential equations
    dXdt = mu*X-kd*X 
    dUdt = -kk
    dNidt = 0.47*kk-(mu*X)/yxni
     
    return vertcat(dXdt, dUdt, dNidt)

# %% declaration of variable (Casadi symbolic)
X = MX.sym('X')
U = MX.sym('U')
Ni = MX.sym('Ni')
x = vertcat(X, U, Ni)

yxni    = MX.sym('yxni')
kn    = MX.sym('kn')
yxco2   = MX.sym('yxco2')
yxo2 = MX.sym('yxo2')
betam  = MX.sym('betam')
ki   = MX.sym('ki')
yxs    = MX.sym('yxs')
ms    = MX.sym('ms')

p = vertcat(yxni, kn, yxco2, yxo2, betam, ki, yxs, ms)
ode = solid_substrate_bioreactor(x,p)
# %%

x0 = [0.004641, 3.5e-3, 0.0]
param = [20.99, 0.00078, 1.15, 2.6, 0.00061, 2.95, 0.894, 0.0913]
solver  = 'cvodes' # solver of integration
tspan   = np.linspace(0,150,100)  
stype = 'rel1'

sensitivity_analysis(x,p,ode, x0, tspan, param, solver, stype)
identifiability(x,p,ode, x0, tspan, param, solver, 0.95)
