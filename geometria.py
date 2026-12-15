import numpy as np
import scipy
from scipy.optimize import least_squares



class geometry_sg():
    """""
    Classe definita per il calcolo dei paramteri geometrici,

        -Calcolo dei parmateri [P_d,Rsg,Nt,R[0],v_max], per risolvere inserisci 3 paramteri (Flowrate e rho) in un dizionario
         come:{'Nt': 200, 'P_d': 1.3,'v_max':1}

        -calcolo dei diametri caratteristici
    """

    """ATTENZIONE NON IMPIEGARE LE COPPIE (NOtE: P_d, Rsg	IGNOTE:R0, Nt)"""

    NAMES = ['P_d', 'Rsg', 'Nt', 'R0','v_max']
    TOL=1e-6
    Boundaries = {'P_d':[1,10], 'Rsg':[1e-6,10], 'Nt':[1,10000], 'R0':[1e-6,10],'v_max':[1e-6,2]}

    def __init__(self, P_d=None, Rsg=None, Nt=None, R0=None, v_max=None,Flow_rate=None, rho=None):

        self.params = {'P_d': P_d, 'Rsg': Rsg, 'Nt': Nt, 'R0': R0, 'v_max': v_max}
        self.Flow_rate = Flow_rate
        self.rho = rho

    fluid_cross_section_sottocanale= lambda omega,R0: (((np.sqrt(3)/4)*omega**2)-np.pi*(R0**2)/2)
    def D_caratt_pitch_triang(self):

        if((self.params['P_d'] is None or self.params['R0'] is None)):
            return ValueError("P_d o R0 non determinati")
        else:
            Omega=self.params['P_d']*2*self.params['R0']
            Dc=4*((((np.sqrt(3)/4)*Omega**2)-np.pi*(self.params['R0']**2)/2))/(np.pi*self.params['R0'])
            return Dc
        
    def D_caratt_cilindro_anulare(Rext,Rint):

        Dc=4*np.pi*((Rext**2)-(Rint**2))/(2*(Rext+Rint)*np.pi)

        return Dc

    #Considero come variabili esterne
    def Set_Ab(self,v_pb,rho_piombo,Flow_rate_Pb):

        self.A_b=Flow_rate_Pb/(rho_piombo*v_pb)

    def Equazioni(self, P_d, Rsg, Nt, R0,v_max):

            pitch = 2 * P_d * R0                      # Pitch = P_d * D, con D = 2*R0
            FLD =(((np.sqrt(3)/4)*pitch**2)-np.pi*(R0**2)/2)
            Ab=self.Flow_rate/(self.rho*v_max)

            
            eq1=(Ab-(FLD*2*Nt*(1.05**2)))  #CONSIDERO UNA CORREZZIONE dell 10% della "stima esagonale"
            eq2=(Ab+Nt*np.pi*(R0**2)-(np.pi*(Rsg)**2)) 
            eq3=self.Flow_rate - self.rho*Ab*v_max

            return [eq1, eq2, eq3]


###ATTENZIONE LEGGIBILITA
    def risolvi(self, guess):
        #CONTROLLO immisione parametri fisici 
        if(self.Flow_rate is None): raise ValueError("Inserisci Flowrate")
        if(self.rho is None): raise ValueError("Inserisci rho")


        #Lista di ignioti e noti
        noti = {k: v for k, v in self.params.items() if v is not None}

        ignote = [k for k in self.NAMES if k not in noti]

        if len(ignote) > 2:
            raise ValueError("Servono esattamente 2 dati (2 equazioni, 4 variabili).")
        
        #Determina Guess
        x0_ignote=[guess[k] for k in ignote]

        #Determina Cond al contorno

        Lower_Bound=[self.Boundaries[k][0] for k in ignote]

        Upper_Bound=[self.Boundaries[k][1] for k in ignote]

        #Sostituisci x nei Paramteri incogniti
        def EQ(x):
            p = dict(noti)
            p.update(zip(ignote, x))
            return self.Equazioni(**p)

        sol = least_squares(EQ, x0_ignote,bounds=(Lower_Bound,Upper_Bound))

        if not sol.success or np.max(np.abs(sol.fun)) > self.TOL:
            raise RuntimeError("Prova un altro guess o controlla i limiti.")
        
        self.params.update(zip(ignote, sol.x))

        return self.params

