# -*- coding: utf-8 -*-
"""
Created on Fri Jul 19 16:38:36 2019

@author: Ricardo Luna Hernández
"""
# %% import the libraries
from casadi import*
import numpy as np
import matplotlib.pyplot as plt
from post_regression_analysis import sensitivity_analysis, identifiability,\
    significance
# %% model declaration
def model_fermentation(x,p):
    # states
    N = x[0]
    X = x[1]
    E = x[2]
    S = x[3]    
    # parameters
    Ks    = p[0]
    Kn    = p[1]
    Yes   = p[2]
    mumax = p[3]
    bmax  = p[4]
    Yxn   = p[5]
    Kd    = p[6]
    # constitutive equations
    mu = mumax*(N/(Kn+N))
    b  = bmax*(S/(Ks+S))    
    # differential equations
    dNdt   = -mu*(X/Yxn) # nitrogen
    dXdt   = mu*X-(Kd*E*X) # biomass
    dEdt   = b*X           # ethanol
    dSdt   = -b*(X/Yes)    # sugar    
    return vertcat(dNdt,dXdt,dEdt,dSdt)
# %% declaration of variable (Casadi symbolic)
N = MX.sym('N')
X = MX.sym('X')
E = MX.sym('E')
S = MX.sym('S')
x = vertcat(N,X,E,S)
Ks    = MX.sym('Ks')
Kn    = MX.sym('Kn')
Yes   = MX.sym('Yes')
mumax = MX.sym('mumax')
bmax  = MX.sym('bmax')
Yxn   = MX.sym('Yxn')
Kd    = MX.sym('Kd')
p = vertcat(Ks,Kn,Yes,mumax,bmax,Yxn,Kd)
ode = model_fermentation(x,p)
# %% experimental data
t_exp   = np.array([0,6,93,210]);
E_exp   = np.array([0,1.58,48.19,98.75]);
S_exp   = np.array([248.4,246.85,166.95,92.53])
# %%
sigma2_x = np.array([1,1,1,1]) # variance of the measurements (probar valores)
tf      = t_exp[-1];
tspan   = np.linspace(0,tf,100)   
x0      = [0.12,0.004,0,248.4] # initial condition
param   = [10,0.01,0.47,0.16,0.3,31,0.0001] # estimated parameters
solver  = 'cvodes' # solver of integration
stype   = 'abs'  # type of sensitivity
Cmax    = 0.95   # threshold correlation coefficient
# %% post-regression analysis
sensitivity_analysis(x,p,ode,x0,tspan,param,solver,stype)
identifiability(x,p,ode,x0,tspan,param,solver,Cmax)
sigma, t_value, CI_l, CI_u=significance(x,p,ode,x0,t_exp,param,solver,sigma2_x)
# %% simulation
dae = {'x':x,'ode':ode,'z':[],'alg':[],'p':p} # dae dictionary
opts  = {'tf':tspan[-1],'grid':tspan,'output_t0':True} # integration options
simulation    = integrator('ode_integration',solver,dae,opts) # integrator object
result      = simulation(x0=x0, p=param) # simulation
#result_u    = simulation(x0=x0, p=param+2*sigma) # upper confidence interval
#result_l    = simulation(x0=x0, p=param-2*sigma) # lower confidence interval 
X           = result['xf'].full()
#X_u         = result_u['xf'].full()
#X_l         = result_l['xf'].full()
# %% plot
plt.subplot(1,2,1)
plt.plot(tspan, X.T[:,2], 'k')
plt.plot(t_exp, E_exp, 'or')
#plt.plot(tspan, X_u.T[:,2], '--b')
#plt.plot(tspan, X_l.T[:,2], '--b')
plt.xlabel('Time (h)')
plt.ylabel('Ethanol (g/L)')

plt.subplot(1,2,2)
plt.plot(tspan, X.T[:,3], 'k')
plt.plot(t_exp, S_exp, 'or')
#plt.plot(tspan, X_u.T[:,3], '--b')
#plt.plot(tspan, X_l.T[:,3], '--b')
plt.xlabel('Time (h)')
plt.ylabel('Sugar (g/L)')
#plt.legend(['Simulation', 'Experiments', 'Confidence interval'])