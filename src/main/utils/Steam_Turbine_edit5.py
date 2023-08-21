import CoolProp
from CoolProp.CoolProp import PropsSI
import numpy as np
import matplotlib.pyplot as plt

HEOS = CoolProp.AbstractState('HEOS','Water')

class SteamTurbine:
    '''information regarding the pump and turbine conditions are stored
    here including the isentropic efficiencies'''

    def __init__(self, t_steam, p_steam, p_condense,eta_t=1, eta_p=1):
        self.T1 = t_steam + 273.15
        self.p1 = p_steam * 1e5
        T1_sat = PropsSI("T","P",self.p1,"Q",0,"HEOS::Water")
        Z1_sat = np.isclose(self.T1,T1_sat,atol=1e-1)
        if Z1_sat:
            self.h1 = PropsSI("Hmass","P",self.p1,"Q",1,"HEOS::Water")/1000 # in kJ/kg
            self.s1 = PropsSI("S","P",self.p1,"Q",1,"HEOS::Water") # in J/(kg K)
        else:
            self.h1 = PropsSI("Hmass","P",self.p1,"T",self.T1,"HEOS::Water")/1000 # in kJ/kg
            self.s1 = PropsSI("S","P",self.p1,"T",self.T1,"HEOS::Water") # in J/(kg K)

        self.p2 = p_condense * 1e5
        
        self.p3 = self.p2
        self.T3 = PropsSI("T","P",self.p3,"Q",0,"HEOS::Water")
        self.h3 = PropsSI("Hmass","P",self.p3,"Q",0,"HEOS::Water")/1000 # in kJ/kg
        self.s3 = PropsSI("S","P",self.p3,"Q",0,"HEOS::Water") # in J/(kg K)
        
        self.p4 = self.p1
        
        self.eta_t = eta_t
        self.eta_p = eta_p
        
        self.h4s = PropsSI("Hmass","P",self.p4,"S",self.s3,"HEOS::Water")/1000 # in kJ/kg
        
    def h2s(self):
        s2s = self.s1
        sg = PropsSI("S","P",self.p2,"Q",1,"HEOS::Water")
        sf = PropsSI("S","P",self.p2,"Q",0,"HEOS::Water")
        hg = PropsSI("Hmass","P",self.p2,"Q",1,"HEOS::Water")
        hf = PropsSI("Hmass","P",self.p2,"Q",0,"HEOS::Water")
        
        if s2s < sg:
            x2s = (s2s - sf)/(sg - sf)
            h_value = x2s * hg + (1-x2s)*hf
        else:
            T2s = PropsSI("T","P",self.p2,"S",self.s1,"HEOS::Water")
            h_value = PropsSI("Hmass","P",self.p2,"T",T2s,"HEOS::Water") 
        return h_value/1000 # in kJ/kg

    def h2(self):
        return self.h1 - self.eta_t * (self.h1 - self.h2s()) # in kJ/kg

    def s2(self):
        hg = PropsSI("Hmass","P",self.p2,"Q",1,"HEOS::Water")
        hf = PropsSI("Hmass","P",self.p2,"Q",0,"HEOS::Water")
        sg = PropsSI("S","P",self.p2,"Q",1,"HEOS::Water")
        sf = PropsSI("S","P",self.p2,"Q",0,"HEOS::Water")
        if self.h2()*1000 < hg:
            x = (self.h2()*1000 - hf)/(hg - hf)
            s_value = x * sg + (1-x)*sf
        else:
            s_value = PropsSI("S","P",self.p2,"H",self.h2()*1000,"HEOS::Water")
        return s_value

    def T2(self):
        s2s = self.s1
        sg = PropsSI("S","P",self.p2,"Q",1,"HEOS::Water")
        if s2s < sg:
            T_value = PropsSI("T","P",self.p2,"Q",0,"HEOS::Water")
        else:
            T_value = PropsSI("T","P",self.p2,"H",self.h2(),"HEOS::Water")
        return T_value
        
    def Work_t(self):
        return self.h2() - self.h1

    def h4(self):
        return self.h3 + (self.h4s - self.h3)/self.eta_p

    def T4(self):
        return PropsSI("T","P",self.p4,"H",self.h4()*1000,"HEOS::Water")

    def s4(self):
        return PropsSI("S","P",self.p4,"H",self.h4()*1000,"HEOS::Water")

    def Work_p(self):
        return self.h4() - self.h3

    def Heat_in(self):
        return self.h1 - self.h4()

    def Efficiency(self):
        return abs(self.Work_t() + self.Work_p())/self.Heat_in()
    
    def T_s_plot(self):
        Temps_low_P = np.linspace(self.T3-5, self.T2() + 25,200)
        Temps_high_P = np.linspace(self.T4(), self.T1 + 25,200)
        fig = plt.figure()
        # plotting the highest and lowest pressure isobars
        plt.plot(PropsSI("S","P",self.p2,"T",Temps_low_P,"HEOS::Water"), Temps_low_P)
        plt.plot(PropsSI("S","P",self.p1,"T",Temps_high_P,"HEOS::Water"), Temps_high_P)
        # states
        s_values = np.array([self.s1, self.s2(), self.s3, self.s4()])
        T_values = np.array([self.T1, self.T2(), self.T3, self.T4()])
        
        plt.scatter(s_values, T_values)

        # drawing line between states
        xs = [s_values[0], s_values[1]]
        ys = [T_values[0], T_values[1]]
        plt.plot(xs, ys, 'bo', linestyle='--')

        xs = [s_values[2], s_values[3]]
        ys = [T_values[2], T_values[3]]
        plt.plot(xs, ys, 'bo', linestyle='--')

        # plotting the saturation states
        Tc = PropsSI("Tcrit", "Water")
        T_range = np.linspace(self.T3 - 10, Tc, 200)
        S_liquid = PropsSI("S","T",T_range,"Q",0,"HEOS::Water")
        S_vapor = PropsSI("S","T",T_range,"Q",1,"HEOS::Water")
        plt.plot(S_liquid, T_range)
        plt.plot(S_vapor, T_range)

        plt.xlabel('specific Entropy (s) in J/(kg K)')
        plt.ylabel('Temperature [deg K]')
        plt.show()




