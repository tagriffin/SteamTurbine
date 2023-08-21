# Aufgabe 8.1 Steam Turbine with Losses
from tt1_Tools import Steam_Turbine_edit5 as ST
import CoolProp
from CoolProp.CoolProp import PropsSI

p1 = 80 # bar
p3 = 0.08 # bar

T1 = PropsSI("T","P",p1*1e5,"Q",0,"Water")
T2 = PropsSI("T","P",p3*1e5,"Q",0,"Water")

P_netto = 100e3 # kW

eta_t = 0.85
eta_p = 0.85

DT = ST.SteamTurbine(T1-273.15,p1,p3,eta_t,eta_p)

Work_turbine = DT.Work_t()
Work_pump = DT.Work_p()
Cycle_eff = DT.Efficiency()
Carnot_eff = 1 - T2/T1

print('The specific turbine work is %.2f kJ/kg' %Work_turbine)
print('The cycle efficiency is %.2f percent' %(Cycle_eff*100))
print('The Carnot cycle efficiency is %.2f percent' %(Carnot_eff*100))

m_steam = P_netto/abs(Work_turbine + Work_pump)
print('The mass flow of steam is %.2f kg/s' %m_steam)

Qdot_zu = m_steam * DT.Heat_in()
print('The heat input is %.2f MW' %(Qdot_zu/1000))

Qdot_ab = -Qdot_zu - m_steam*(Work_turbine + Work_pump)
print('The heat loss is %.2f MW' %(Qdot_ab/1000))

# plot the cycle in a T-s-Diagram
DT.T_s_plot()
