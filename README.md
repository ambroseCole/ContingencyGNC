Phase 1: Creating a simulation suite  

Right now, the goal is to create a usable simulation suite with a reasonable
representation of a variety of reaction-wheel based ADCS
systems that can be configured and run in a monte carlo format.
The idea is that configurations should be easy to change so this can be
extended to a more novel investigation of particular GNC phenomena, especially
for non-CubeSat setups.  

Folder layout:  
analysis - plots and figures  
attitude - quaternion and other arithmetic  
config - global config & scenario setup  
control - LQR, control laws, etc.  
dynamics - EOMs, integration  
environment - environmental torques, etc.  
sim - single simulation & monte carlo setup  