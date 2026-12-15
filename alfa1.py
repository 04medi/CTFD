import numpy as np
import skfem as fem
from skfem.helpers import dot,grad
import geometria
import scipy
import triangle as tr
import  matplotlib.pyplot  as plt
import skfem.visuals.matplotlib
class heat_condutivity():
    
    def __init__(self,Geometria,T_Pb_in,T_Pb_Out,Materiali=None):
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
    K_eff= lambda rho,Cp,alfa_l,eddy_m,Prt: rho*Cp*(alfa_l+eddy_m/Prt)

    def u_velocita(self,V_Max,Mesh_Punti,forma):
        N=Mesh_Punti.shape[0]
        for nome, par in forma.items():
            if nome in forma: R_int=par[1]   #Prendo Il raggio interno ['a':[R_ext,R_int]]

        #x=Mesh.Punti
        r=np.sqrt()

        return V_Max*(1-r/R_int)**(1/7.5)

    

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

    #DA FARE
    def Cilindro(self,dx_lattice,dx_bound,R1,R2):

        pass


    def parabolic_solve_fluid_cilindro(self,fluido,forma,rho,Cp,Keff,v_max,T_w,T_in,L,dz,theta,U_int):
            
            """
            INPUT
            -dx_mesh spessore cella                                     TIPO: float     
            -dx_Contorno                                                TIPO: float
            -Fluido                                                     Tipo_: Stringa ['Pb','Acqua_Satura']
            -forma                                                      Tipo : Dizionario ['Cilindro':[R1,R2]] oppure[R_esagono,R_cilindro]]
            -v_max velocita massima nel fluido                          TIPO: float
            -keff  parametro conducibilita efficace del fluido          TIPO: float
            -rho   densità fluido                                       TIPO: float
            -Cp    densità termica fluido                               TIPO: float
            -U_int conducibilità termica sul bordo esterno al cilindro  TIPO: float
            -U_ext conducibilità termica sul bordo interno al cilindro  TIPO: float
            -T_w   Temperatura dell'acqua                               TIPO: vettore di Z parametri con le temperature dell'acqua  float
            -T_in  Temperatura iniziale del fluido                      TIPO: float  
            """

            #Errore di immisione
            if fluido not in self.Fluidi: SyntaxError("Immetti un fluido accettabile")
            
            #Discretizzazione asse z
            Nz=round(L/dz)
            T_w=np.zeros(Nz)+T_w

            #Estrai variabili
            R_Esagono,R_Cilindro=forma['Esagono_Cilindro']
            Fattore=0.01/2  #Dimezzare il fattore fa crescere n_mesh al quadrato -- F=0.02-> n_mesh**2

            #Creazione Mesh  (x,y)
            for nome, par in forma.items():
                if nome not in self.FORME:
                    raise ValueError(f"Forma '{nome}' non valida. Opzioni: {list(self.FORME)}")
                else:
                    mesh=self.FORME[nome](R_Esagono,R_Cilindro,Fattore)      # parametri posizionali
            

              

            #Definisci il Contorno nella mesh
            mesh = mesh.with_boundaries({'interno': lambda x: np.hypot(x[0], x[1]) < R_Cilindro*1.01})
            #Forma Base spazio
            Base= fem.Basis(mesh,fem.ElementTriP1())  #MEDESIOMO TIPO DI TOPOLOGIA
            #Definisci il contorno
            fb = fem.FacetBasis(mesh, fem.ElementTriP1(), facets=mesh.boundaries['interno'])

            #Forme Bilineari
            @fem.BilinearForm
            def massa(Ni,Nj,_):
                return rho*Cp*v_max*Ni*Nj  #RICORDA rho*Cp(T)

            @fem.BilinearForm()
            def diffusione(Ni,Nj,_):
                return Keff*dot(grad(Ni),grad(Nj))  #ricorda keff(T)
            
            @fem.BilinearForm()
            def Robin_int(Ni,Nj,_):
                return U_int*Ni*Nj

            #Forma Lineare
            @fem.LinearForm()
            def l(Nj,_):
                return U_int*Nj

            #Assembla Matrici
            M=massa.assemble(Base)#ATTENZIONE DIPENDE DALLA MAPPATURA DELLA MESH
            D=diffusione.assemble(Base)
            R_int=Robin_int.assemble(fb)
            F=l.assemble(fb)

            B=(D+R_int)
            A=(M/dz)+theta*(B)
            #Fattorizzo LU
            lu = scipy.sparse.linalg.splu(A.tocsc())
            C= ((M/dz)-(1-theta)*B)

            #Condizioni al contorno
            N= mesh.nvertices
            #N= mesh.nvertices #Array dim(Base)=[n,n]  #CONTROLLA
            T = np.zeros((N, Nz+1)); T[:, 0] = T_in   

            #   A@Tn+1=C@Tn +theta*Fn+1 +(1-theta)*Fn

            #Distribuzione di Velocità

  
            for n in range(Nz):

                #Ricalcolo matrici             

                b=C@T[:,n] +theta*T_w[n]*F +(1-theta)*T_w[n-1]*F
                T[:,n+1]=lu.solve(b)

            skfem.visuals.matplotlib.plot3_meshtri(mesh,T[:,0])
            skfem.visuals.matplotlib.plot3_meshtri(mesh,T[:,-1])

            plt.show()

            return T

    