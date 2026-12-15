
import numpy as np
class materiali():
        def __init__(self):
                self.MATERIALI()
        def piombo(T_Pb):
                "Fornisce k,rho,viscosita,Cp"

                k_piombo =lambda T_Pb: 9.2+0.011 * T_Pb
                rho_Pb =lambda T_Pb: 11441-1.2785 * T_Pb#T[K]
                viscosita_Pb_dinamica =lambda T_Pb: (4.55e-4 )*np.exp(1069/T_Pb)#T[K]     
                cal_specifio_Pb =lambda T_Pb: 176.2-((4.923e-2)*T_Pb)+(1.544e-5)*(T_Pb**2)-(1.524e6)/(T_Pb**2)#T[K]
                
                return k_piombo(T_Pb),rho_Pb(T_Pb),viscosita_Pb_dinamica(T_Pb),cal_specifio_Pb(T_Pb)

        def acqua_Satura():
                
                viscosita_w=4.6e-5  #[Pa*s] HP x=0.5% P=180bar
                densità_w=214 #[Kg/m3] HP x=0.5% P=180bar
                cal_specifio_W = 13e3 #[J/(Kg*k)]

        def He(T_He):

                k_He=0.155*35 #Assumo il caso inferiore rispetto allo studio con x35
        def T91(T):
                k_T91 = 29 #W/mK