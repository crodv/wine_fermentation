# -*- coding: utf-8 -*-
"""
Created on Tue Jul  2 15:42:12 2019

@author: Ricardo Luna Hernández
"""
# %% import the libraries
from casadi import*
import numpy as np
import matplotlib.pyplot as plt
from post_regression_analysis import sensitivity_analysis, identifiability,\
    significance
# %% Example 1 Session 3.3 sensitivity analysis  
# states
x  = MX.sym('x') 
# parameters
k1 = MX.sym('k1') 
k2 = MX.sym('k2')
p = vertcat(k1,k2) # parameters vector
a = 126.2;
b = 91.9;
# differential equation
ode = k1*(a-x)*(b-x)**2-k2*x**2
x_init = [0] # initial condition
param  = [4.6006e-06,2.8479e-4] # estimated parameters
tf     = 39;
tspan  = np.linspace(0,tf,100)
solver = 'cvodes'
stype  = 'rel1'  # type of sensitivity

# 'asb': sensisibilidad absoluta
# 'absp': sensibilidad * valor nomimal parámetro
# 'rel1': sensibilidad * (valor nominal parámetro/valor estado)
# 'rel2': sensibilidad * (valor nominal parámetro/max valor estado)
# 'norm': valor absoluto |sensibilidad * (valor nominal parámetro/max valor estado)|
# 'mean': sensibilidad normalizada relativa promedio en el tiempo


# sensitivity_analysis? # documentación 
sigma2_x = 1.68; # variance of the measurements
Cmax    = 0.95; # threshold correlation coefficient 







# %% experimental data
t_exp =  np.array([0,1,2,3,4,5,6,7,9,11,14,19,24,29,39])
x_exp =  np.array([0,1.4, 6.3, 10.5, 14.2, 17.6, 21.4, 23.0, 27.0, 30.5, 34.4, 
          38.8,41.6,43.5,45.3])
# %% sensitivity analysis
sensitivity_analysis(x,p,ode,x_init,tspan,param,solver,stype)
# %% identificability analysis
identifiability(x,p,ode,x_init,tspan,param,solver,Cmax)
# %% significance analysis
sigma, t_value, CI_l, CI_u=significance(x,p,ode,x_init,t_exp,param,solver,sigma2_x)
# %% simulation
dae = {'x':x,'ode':ode,'z':[],'alg':[],'p':p} # dae dictionary
opts  = {'tf':tspan[-1],'grid':tspan,'output_t0':True} # integration options
simulation    = integrator('ode_integration',solver,dae,opts) # integrator object
result      = simulation(x0=x_init, p=param) # simulation
result_u    = simulation(x0=x_init, p=param+2*sigma) # upper confidence interval
result_l    = simulation(x0=x_init, p=param-2*sigma) # lower confidence interval 
X           = result['xf'].full()
X_u         = result_u['xf'].full()
X_l         = result_l['xf'].full()
# %% plot
plt.plot(tspan, X.T, 'k')
plt.plot(t_exp, x_exp, 'or')
plt.plot(tspan, X_u.T, '--b')
plt.plot(tspan, X_l.T, '--b')
plt.xlabel('Time (h)')
plt.ylabel('$NO_{2}$')
plt.legend(['Simulation', 'Experiments', 'Confidence interval'])