import numpy as np
import skfem as fem
from skfem.helpers import dot,grad
import geometria as geo
import scipy
import triangle as tr
import  matplotlib.pyplot  as plt
import skfem.visuals.matplotlib
import dimensionless_group as dg
import material_property as mp


class heat_condutivity():
    
    def __init__(self,Geometria,T_Pb_in,T_Pb_Out,C=1,Materiali=None):
        """
        INPUT
        -Geometria è un dizionario dei vari param geometrici es: {'P_d':x, 'Rsg':y, 'Nt':z, 'R':R0,'v_max':V}
        -Nt è Int>0, è float P_d>1 ,Rsg,R0 sono float >0 

        -Materiali Dizionario che elenca i materiali, correlati a Raggio Esterno e Spessore, dal più esterno al più interno
        ESEMPIO ("Pb":[Inf,Inf],.....,"W":[R_N,T_N])   

        !!!ATTENZIONE COND al Contorno!!!

        1-Il primo materiale se liquido può essere considerato come infinito
        2-Nel raggio più interno si deve rispettare ----R_N=T_N----

        MATERIALI:
        "T91","W"(Acqua),"He","Pb"
        """
        """
        Fornisce Gradiente di Temperatura dell'SG
        """
        self.sensibilità= C                   
        self.T_Pb_in = T_Pb_in  #[k]
        self.T_Pb_Out = T_Pb_Out  #[k]
        self.Geometria =Geometria
        self.Fluidi =['Pb','Acqua_Sotto_Satura','Acqua_Satura','Vapore_Surriscaldato']
        self.FORME ={'Esagono_Cilindro':self.Esagono_Cilindro,'Cilindro':self.Cilindro}

    def R_Convezione(h_Cv,R_i,L):     #1/(h_Cv*Perimetro)
        #R_i ipotizzo un raggio interno
        return 1/(h_Cv*2*np.pi*R_i*L)
    
    def R_Conduzione_cilindrica(k, Ro,Ri,L):
        return np.log(Ro/Ri)/(2*np.pi*k*L) 

    h_Cv=lambda Nu,k,Deq: Nu*k/Deq

    #-------------------------------HP caso piombo-------------------
    def eddy_m(Re,v_pb,x,R_cilindro,R_Esagono,kappa=0.41):
        """
        Hp ipotizzo di fare un'interpolazione nodale
        x_i = basis.doflocs[0]=x[0]  
        y_i = basis.doflocs[1]=x[1]
        """
        apotema=R_Esagono*np.sqrt(3)/2


        f = 0.316*Re**-0.25               # un numero
        u_tau = v_pb*np.sqrt(f/8)  

        d=np.maximum(np.hypot(x[0], x[1]) - R_cilindro, 0.0)

        theta=np.arctan2(x[1],x[0])
        theta=np.mod(theta + np.pi/6, np.pi/3) - np.pi/6
        delta = (apotema/np.cos(theta) )-R_cilindro

        nu=np.clip(1-(d/delta))

        eddy_m=(kappa*delta*u_tau/6)*(1-nu**2)*(1+2*nu**2)

        return eddy_m
    
    def Keff(self,prop_piombo_n12,u_t,x,R_cilindro,R_Esagono,Deq_Pb,n,Nz):
        """
        Hp ipotizzo di fare un'interpolazione nodale
        x = basis.doflocs[0]
        y = basis.doflocs[1]
        """
        #Prop Piombo

        rho_m, visc_m, k_m, Cp_m=prop_piombo_n12
        nu_m= visc_m/rho_m

        #Gruppi Adim
        Re_Pb=dg.Re(rho_m,u_t,Deq_Pb,visc_m)
        Pr_Pb=dg.Pr(visc_m,Cp_m,k_m)

    
        alfa_l=k_m/(rho_m*Cp_m)
        eddy_m=heat_condutivity.eddy_m(Re_Pb,u_t,x,R_cilindro,R_Esagono)

        #Prt=dg.Prt_Chen_Talk(Re_Pb,Pr_Pb) =6.58  
        eddy_h=dg.eddy_h_Kays(Pr_Pb,eddy_m,nu_m)

        alfa_eff=(eddy_h)+alfa_l

        keff= rho_m*Cp_m*(alfa_eff)
   
        return keff



    def u_velocita(self,T_n12,prop_piombo_n12,Deq_Pb,Flowrate_LD,kappa=0.41):
        #Profilo di Reichardt
        """
        Hp ipotizzo di fare un'interpolazione nodale
        x = basis.doflocs[0]
        y = basis.doflocs[1]
        """

        #Definisci Parametri Interni

        x=self.Base.doflocs

        R0=self.Geometria['R0']
        Omega=self.Geometria['P_d']*2*R0

        #Evoca Matrice di distribuzione
        w,A =heat_condutivity.matrice_distribuzione(self)
        
        A_cella = (np.sqrt(3)/2)*Omega**2 - np.pi*R0**2
        #Controllo coerenza
        if(abs(A - A_cella)/A_cella > 1e-2): raise(ValueError("Aree CFD non coerenti"))

        #Estraggo Prop Piombo
        k_pb_n,rho_Pb,visc_Pb_n,Cp_Pb_n=mp.materiali.piombo(T_n12)

        rho_m, visc_m, k_m, Cp_m=prop_piombo_n12
        nu_m = visc_m/rho_m

        u_tratto=Flowrate_LD/(rho_m*A_cella)  #velocità dal flowrate

        #Velocità tang
        Re_Pb=dg.Re(rho_m,u_tratto,Deq_Pb,visc_m)
        f=dg.f_blasius(Re_Pb)

        u_tau=u_tratto*np.sqrt((f)/8)
        
        d = np.maximum(np.hypot(x[0], x[1]) - R0, 0.0)
        yp=d*u_tau/nu_m

        us=u_tau*(np.log(1+kappa*yp)/kappa+ 7.8*(1 - np.exp(-yp/11) - (yp/11)*np.exp(-yp/3)))

        # normalizzazione sulla portata massica
        u_nodal = Flowrate_LD*us/(w @ (rho_Pb*us))

        
        
        #Verifica stato degli array
        mdot_calc = w @ (rho_Pb*u_nodal)
        if not np.isclose(mdot_calc, Flowrate_LD, rtol=1e-12, atol=0.0):
            #print("n =", n)
            print("mdot_calc:", mdot_calc, "Flowrate_LD:", Flowrate_LD)
            print("finiti us, rho, u:", np.isfinite(us).all(), np.isfinite(rho_Pb).all(), np.isfinite(u_nodal).all())
            print("T_pb min/max:", np.nanmin(T_n12), np.nanmax(T_n12))
            print("u_tau, nu_m, rho_m:", u_tau, nu_m, rho_m)
            raise AssertionError("portata non conservata")
        
        assert np.isclose(w @ (rho_Pb*u_nodal), Flowrate_LD, rtol=1e-10,atol=1e-1)

        return u_nodal,u_tratto

    #HP uso u_tratto a n
    def delta_P(self,Deq,k,dz,u_t,A_flow,Flow_rate,prop_piombo_n12,s=-1):
        #s=-1 è un flusso verso il basso
        #s=+1 è un flusso verso l'alto
        #Caso In circolazione forzata, k=n
        #Calcola la perdita di pressione a z

        rho_new, visc_new, k_new, Cp_new=prop_piombo_n12[:,k]
        rho_12,visc_12,k_12,Cp_12=0.5*(prop_piombo_n12[:,k]+prop_piombo_n12[:,k-1])

        u_new = Flow_rate/(rho_new*A_flow) 
        #proprietà del piombo Media 12
        u_12 = 0.5*(u_t[k-1] + u_new)

        Re_12=dg.Re(rho_12,u_12,Deq,visc_12)
        f=dg.f_petukhov(Re_12)
        g=9.81

        dP_lineare=dz*f*rho_12*(u_12**2)/(Deq*2)   
        dp_Acc = 0.5*rho_12*(u_new**2 - u_t[k-1]**2)
        dp_grav = s*rho_12*g*dz

        dP=dP_lineare+dp_Acc+dp_grav
        return dP
  

    # Coordinate dei vertici [0,0]
    def Esagono_Cilindro(self,R_esagono,R_cilindro,Fattore):
        
        dx_bound=R_cilindro*Fattore
        dx_lattice=R_cilindro*Fattore   

        if(R_cilindro>(R_esagono*np.sin(np.pi/3))):
            raise(ValueError("Il P/d ratio è troppo basso, la geometria non è accettabile"))


        def punti_poligono_isoscele(R,n_punti):
            
            #Fornisce un array in forma [[xi,yi],..[xn,yn]]
            theta=2*np.pi*np.arange(n_punti)/n_punti

            return np.column_stack((R*np.cos(theta),R*np.sin(theta)))

        def connettore(punti,n_punto_iniziale):
            #fornisce un array in forma [n_iniziale,n+1],..[n+k,n_iniziale]] che connette topologicamente i punti in circolo
            #Hp si parte dal primo punto dell'array e così via 
            k=len(punti)
            n_punti=np.arange(k)+n_punto_iniziale
            segmenti = np.column_stack((
                n_punti,
                np.roll(n_punti, -1)
            ))
            return segmenti

        #Geometria Esagono
        punti_esagono=punti_poligono_isoscele(R_esagono,6)
        segmenti_esagono=connettore(punti_esagono,0)

        #Geometria cilindro
        n_cil = int(np.ceil(2*np.pi*R_cilindro/dx_bound))
        punti_cil=punti_poligono_isoscele(R_cilindro,n_cil)
        segmenti_cil=connettore(punti_cil,len(punti_esagono))

        #Connetti le geometrie
        punti=np.vstack((punti_esagono,punti_cil))
        segmenti=np.vstack((segmenti_esagono,segmenti_cil))
        holes_coord=np.array([[0,0]])
        # Geometria in ingresso
        A = {'vertices': punti,'segments': segmenti,'holes':holes_coord}

        # Geneazione mesh
        area_max = np.sqrt(3)/4 * dx_lattice**2
        B = tr.triangulate(A, f'pq30a{area_max:.12e}')   
        #Verifica
        if 'triangles' not in B:
            raise RuntimeError("Triangle non ha generato alcun elemento")

        mesh = fem.MeshTri1(B['vertices'].T,B['triangles'].T.astype(np.int64))

        return mesh
    def Cilindro(self):
        pass
    #DA FARE
    def Cilindro(self,dx_lattice,dx_bound,R1,R2):

        pass


    def parabolic_solve_fluid_cilindro(self,fluido,forma,Flowrate_LD,T_w,T_in,L,dz,theta,U_int,Fattore=0.04):
            
            """
            INPUT
            -Fluido                                                     Tipo_: Stringa ['Pb','Acqua_Satura']
            -forma                                                      Tipo : Dizionario ['Cilindro':[R1,R2]] oppure[R_esagono,R_cilindro]]
            -Flowrate                                                   Tipo : float
            -Lunghezza                                                  Tipo : float
            -dz spessore differenziazione                               Tipo : float
            -U_int conducibilità termica sul bordo esterno al cilindro  TIPO: float
            -T_w   Temperatura dell'acqua                               TIPO: vettore di Z parametri con le temperature dell'acqua  float
            -T_in  Temperatura iniziale del fluido                      TIPO: float  
            -Fattore:  Dimezzare il fattore fa crescere n_mesh al quadrato -- F=0.02-> n_mesh**2
            """

            #Errore di immisione
            if fluido not in self.Fluidi: SyntaxError("Immetti un fluido accettabile")
            
            #Discretizzazione asse z
            Nz=round(L/dz)


            #Estrai variabili Geometriche
            geo_1=geo.geometry_sg(**self.Geometria)

            Deq_Pb=geo_1.D_caratt_pitch_triang()


            R_Esagono,R_Cilindro=forma['Esagono_Cilindro']

            #Creazione Mesh  (x,y)
            for nome, par in forma.items():
                if nome not in self.FORME:
                    raise ValueError(f"Forma '{nome}' non valida. Opzioni: {list(self.FORME)}")
                else:
                    mesh=self.FORME[nome](R_Esagono,R_Cilindro,Fattore)      # parametri posizionali
            
            #Definisci il Contorno nella mesh
            mesh = mesh.with_boundaries({'interno': lambda x: np.hypot(x[0], x[1]) < R_Cilindro*1.01})
            #Forma Base spazio
            self.Base= fem.Basis(mesh,fem.ElementTriP1())  #MEDESIOMO TIPO DI TOPOLOGIA
            print(self.Base)
            #Definisci il contorno
            self.fb = fem.FacetBasis(mesh, fem.ElementTriP1(), facets=mesh.boundaries['interno'])

            #Forme Bilineari


            @fem.BilinearForm
            def massa(Ni,Nj,w):
                return w.rho*w.Cp*w.v*Ni*Nj  #RICORDA rho*Cp(T)

            @fem.BilinearForm()
            def diffusione(Ni,Nj,w):
                return w.Keff*dot(grad(Ni),grad(Nj))  #ricorda keff(T)
            
            @fem.BilinearForm()
            def Robin_int(Ni,Nj,_):
                return U_int*Ni*Nj

            #Forma Lineare
            @fem.LinearForm()
            def l(Nj,_):
                return U_int*Nj

            #Assembla Matrici al Bordo

            R_int=Robin_int.assemble(self.fb)
            F=l.assemble(self.fb)

            #Condizioni al contorno
            N= mesh.nvertices #Array dim(Base)=[n,n]  #CONTROLLA
            T = np.zeros((N, Nz+1)); T[:, 0] = T_in   
            T_w=np.zeros(Nz)+T_w

            #Inizializzo vettore velocità medie
            u_t=np.zeros(Nz)

            #inizializzo matrice [rho_m, visc_m, k_m, Cp_m] (4*Nz)  
            prop_piombo_n12=np.zeros((4,Nz))
            #Vettore di dim=Nz dove [0,dP1,..] con dP1=P1-P0
            dP=np.zeros((Nz+1))  
            #Vettore h_pb
            H_Pb=np.zeros(Nz+1)
            #Vettori
            Tb_arr=np.zeros(Nz+1)

            T_parete_arr=np.zeros(Nz+1)
            #   A@Tn+1=C@Tn +theta*Fn+1 +(1-theta)*Fn
            for n in range(Nz):

                #Calcolo Spettro Temperatura
                if(n>0):T_n12=1.5*T[:,n]-0.5*T[:,n-1]
                else:T_n12=T[:,n]

                #Vettori (sui vertici) delle proprietà del piombo
                k_pb_n,rho_Pb_n,visc_Pb_n,Cp_Pb_n=mp.materiali.piombo(T_n12)

                w,A_flow=heat_condutivity.matrice_distribuzione(self)
                rho_m = (w @ rho_Pb_n)/A_flow
                visc_m = (w @ visc_Pb_n)/A_flow
                k_m=(w @ k_pb_n)/A_flow
                Cp_m=(w @ Cp_Pb_n)/A_flow

                prop_piombo_n12[:,n]=[rho_m, visc_m, k_m, Cp_m]

                #Interpola sulle Basi
                rho_Pb_inter=self.Base.interpolate(rho_Pb_n)
                Cp_Pb_inter=self.Base.interpolate(Cp_Pb_n)



                #Distribuzione Velocità
                us_nodal,u_t[n]=heat_condutivity.u_velocita(self, T_n12,prop_piombo_n12[:,n],Deq_Pb, Flowrate_LD)

                #Distribuzione Coduttività
                Keff=heat_condutivity.Keff(self,prop_piombo_n12[:,n], u_t[n],self.Base.doflocs, R_Cilindro, R_Esagono, Deq_Pb,n,Nz)

                #Ricalcolo matrici
                M=massa.assemble(self.Base,rho=rho_Pb_inter,Cp=Cp_Pb_inter,v=self.Base.interpolate(us_nodal))
                D=diffusione.assemble(self.Base,Keff=self.Base.interpolate(Keff))

                B=(D+R_int)
                A=(M/dz)+theta*(B)
                C= ((M/dz)-(1-theta)*B)

                #Calcolo Soluzione per Nz
                b=C@T[:,n] +theta*T_w[n]*F +(1-theta)*T_w[n-1]*F
                T[:,n+1]=fem.solve(A,b)

                #POST PROCESSING
                #Distribuzione Pressione
                if(n>0):dP[n] = heat_condutivity.delta_P(self,Deq_Pb,n,dz,u_t,A_flow,Flowrate_LD,prop_piombo_n12)
                #H_Pb
                H_Pb[n],Tb_arr[n],T_parete_arr[n]=heat_condutivity.post_process(self,T[:,n],M,R_int,T_w[n])

                

            return T,mesh,dP,H_Pb,T_parete_arr,Tb_arr

    
    def matrice_distribuzione(self):
        #NORMALIZZAZIONE
        @fem.BilinearForm
        def mass_geo(Ni, Nj,_):
                return Ni*Nj  

        #Definisci Matrice di massa
        m_geo=mass_geo.assemble(self.Base)
        w=m_geo@np.ones((m_geo.shape)[0]) 
        A=w.sum()   #A= 1.T@M@1 
        return w,A

    def pesi_bordo(self):
        @fem.BilinearForm

        def mass_bordo(Ni, Nj, _):
            return Ni*Nj
        
        t_b = mass_bordo.assemble(self.fb) @ np.ones(self.Base.N)
        circ=t_b.sum()

        return t_b,circ

    def post_process(self,T,M,R,T_w):
        #ATTENZIONE APPLICABILE SOLO A n-esimo ciclo (n-esima cella z l)
        #inserisci solo Matrice T[:,n] per n-esima matrice
        
        N= self.Base.N

        q_z=np.ones(N)@R@(T-T_w)
        Tb=np.ones(N)@M@T/(np.ones(N)@M@np.ones(N))

        t_b, circ= heat_condutivity.pesi_bordo(self)

        T_parete_media= t_b@T/circ

        if(np.abs(Tb-T_parete_media)<1e-3): return 0,Tb,T_parete_media
        
        else: return q_z/(circ*(Tb-T_parete_media)),Tb,T_parete_media









