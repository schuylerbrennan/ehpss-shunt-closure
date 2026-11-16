# ehpss-shunt-closure
This code simulates hemodynamics in the portal vein networks of healthy and EHPSS dogs. It is equipped to simulate shunt closure and simultaneously grow the portal network is blood flow is redirected through the liver. It was used to produce the results found in:


A more detailed description of the methods, including parameter values and references, can be found there. 

# 🏁 🏃‍♀️ How to run 

This model uses a combination of MATLAB, C++, and Fortran code. The MATLAB interface calls all instances of C++ and Fortran code, but both must be installed on your local computer to run the code. To run in MATLAB:

- Call RunCode('Run', 'EHPSS', *, 1) in MATLAB to run the fluids simulation. Replace * with an integer of your choice. This will serve as the ID number for this simulation. You can also replace 'EHPSS' with "Healthy' or 'EHPSS_NoShunt' the run the simulation on the healthy or EHPSS network with the shunt removed.
- If the network you are running has a shunt, you will be asked to identify the shunt vessel ID. For the provided EHPSS network, this is 4.

# 📉 📊 How to plot

- RunCode('Plot', 'EHPSS', *, 1). Replace * with the ID number you used to run the simulation.
- To change plotting options, edit Plot_Model_Data.m. The default plotting option is to plot the hemodynamic predictions over one cardiac cycle. To choose which cardiac cycle (if you ran a long-term simulation), change the variable named hours on line 70.
- You will also have the option to plot over time, create a new NRRD file, or generate box plots. You can turn these options on by editing the variable assignments in lines 6-10 of Plot_Model_Data.m. 


