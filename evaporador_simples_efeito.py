# -*- coding: utf-8 -*-
"""
Created on Sun May 18 16:09:50 2025

@author: Luis

Evaporador Único Efeito:
    
    Hipóteses assumidas:
        i) Equilíbrio liq-vap dentro do tanque
            => Pressão e Temperatura do produto de topo e fundo são iguais
        ii) Não há perda para o ambiente

    Variáveis:
        F: vazão de entrada
        L: vazão de concentrado
        V: vazão de saida
        S: vazão de vapor
        x_in: concentração de entrada
        x_out: concentração de saída
        T_in: Temp. de entrada
        T_out: Temp. de saida
        T_vap: Temp. do Vapor
        P_in: Pressão de entrada
        P_out: Pressão de saida
        P_vap: Pressão do Vapor
        h_in: entalpia de entrada
        h_out: entalpia do concentrado
        H_out: entalpia de saída
        H_vap: entalpia de vapor saturado
        h_liq: entalpia de liq. saturado
        DH_vap: entalpia de vaporização
        Q_dot: Calor trocado
        U: Coef. de Troca Térmica
        A: Área de Troca Térmica
        
    Equações usadas:
        Balanço Global:
            F = L + V
        Balanço por componente:
            F*x_in = L*x_out
        Balanço de Energia global:
            F*h_in + S*DH_vap = L*h_out - V*H_out
        Calor transferido:
            Q_dot = S*DH_vap
            Q_dot = U*A*(T_vap - T_out)
        Calculo de entalpias:
            DH_vap = H_vap - h_liq
            
    Note que:
        temos 17 variáveis e 6 equações e com isso temos 2 situações:
            i) mistura diluida: sem EPE
        Assumindo que não há Elevação no Ponto de Ebulição(EPE) as entalpias
        podem ser encontradas por função de estado:
            h_in = h(T_in) ou h(T_in,P_in)
            h_out = h(T_out) ou h(P_out)
            H_out = H(T_out) ou H(P_out)
            H_vap = H(T_vap) ou H(P_vap)
            h_liq = h(T_vap) ou h(P_vap)
            
        Obs: sempre que aparece h-> liq saturado e H-> vap saturado; 
        exceto: h(T_in,P_in), que pode ser um liq subresfriado

        Com isso agora temos 17 var. e 11 eq.
        Portanto informando: 
            T_in (ou P_in), T_out (ou P_out), T_vap (ou P_vap),
        e 3 das seguintes variáveis:
            F, L, V, S, x_in, x_out, Q_dot, U, A
                
                => O sistema é possivel de se resolver
    ---------------------------------------------------------------------------
            ii) Dado uma função Cp(x)
        Assumindo que foi dado uma equação para Cp em função da concentração do
        soluto (Cp = Cp(x)). Geralmente Cp(x) é uma serie de Taylor truncada no
        primeiro termo: Cp(x) = a + b*x
        
        Com isso podem ser encontradas por função de estado:
            h_in = Cp(x_in)*T_in
            h_out = Cp_(x_out)*T_out
            H_out = Cp(0)*T_out
            H_vap = Cp(0)*T_vap
            h_liq = Cp(0)*T_vap
            
        obs: Geralmente vem associada com ua EPE, mas não necessariamente.
            
        Agora as equações podem ser escritas como:
            F = L + V
            F*x_in = L*x_out
            F*Cp(x_in)*T_in + S*DH_vap = L*Cp(x_out)*T_out - V*Cp(0)*T_out
            Q_dot = S*DH_vap
            Q_dot = U*A*(T_vap - T_out)
            DH_vap = Cp(0)*T_out - Cp(x_out)*T_out

        Com isso agora temos 13 var. e 6 eq.
        Portanto informando 7 das seguintes variaveis:
            F, L, V, S, x_in, x_out, Q_dot, U, A, T_out, T_vap, DH_vap
                
                => O sistema é possivel de se resolver
    -------------------------------------------------------------------

            iii) Elevação do Ponto de Ebulição (EPE)
    Assumindo que há Elevação no Ponto de Ebulição (EPE) e for dado uma 
    equação par Cp em função da concentração do soluto (Cp = Cp(x))
    podem ser encontradas por função de estado:
        h_in = Cp(x_in)*T_in
        h_out = Cp_(x_out)*T_out
        H_out = Cp(0)*T_out
        H_vap = Cp(0)*T_vap
        h_liq = Cp(0)*T_vap
    
    obs: geralmente Cp(x) é uma serie de Taylor truncada no primeiro termo:
        Cp(x) = a + b*x
        
    Agora as equações podem ser escritas como:
        F = L + V
        F*x_in = L*x_out
        F*Cp(x_in)*T_in + S*DH_vap = L*Cp(x_out)*T_out - V*Cp(0)*T_out
        Q_dot = S*DH_vap
        Q_dot = U*A*(T_vap - T_out)
        DH_vap = Cp(0)*T_out - Cp(x_out)*T_out
    
    Com isso agora temos 13 var. e 6 eq.
    Portanto informando 7 das seguintes variaveis:
        F, L, V, S, x_in, x_out, Q_dot, U, A, T_out, T_vap, DH_vap
            
        => O sistema é possivel de se resolver
    -------------------------------------------------------------------

"""
from dataclasses import dataclass
from typing import Optional
import CoolProp.CoolProp as CP
import sympy as sp

@dataclass
class corrente:
    name: Optional[str] = None         # nome do solvente
    #em 99.999999% vai ser água... mas para garantir né
    m_dot: Optional[float] = None      # kg/s
    T: Optional[float] = None          # K
    P: Optional[float] = None          # Pa
    x: Optional[float] = None          # fração mássica (soluto)
    Q: Optional[int] = None            # 0 = líquido, 1 = vapor
    h: Optional[float] = None          # J/kg
    
    def atualizar(self):
        if self.T is not None and self.P is not None:
            try:
                self.h = CP.PropsSI('H','P',self.P,'T',self.T,self.name)
            except:
                self.h = None
        if self.T is None and self.P is not None:
            self.T = CP.PropsSI('T','P',self.P,'Q',self.Q,self.name)
        if self.P is None and self.T is not None:
            self.h = CP.PropsSI('H','T',self.T,'Q',self.Q,self.name)
        if self.P is not None and self.h is None:
            self.h = CP.PropsSI('H','P',self.P,'Q',self.Q,self.name)
    def __str__(self):
        return (
            f"fluid: {self.name}\n"
            f"fluxo mássico: {self.m_dot} [kg/s]\n"
            f"Temperatura: {self.T} [K]\n"
            f"Pressão: {self.P} [Pa]\n"
            f"Q: {self.Q}\n"
            f"Entalpia: {self.h}\n"
            f"Concentração: {self.x} [-]\n"
        )



class evaporador:
    def __init__(self,
                 entrada:corrente, topo:corrente,
                 fundo:corrente, vapor:corrente,
                 U:float = None, A:float = None,
                 debug:bool = None):
        
        #correntes do sistema
        self.F = entrada
        self.V = topo
        self.L = fundo
        self.S = vapor
        
        #Entalpias da corrente de vapor antes e depois do processo
        self.H_vap = None
        self.h_liq = None
        self.DH_vap = None
        
        #Propriedades do trocador
        self.U = U              # W/m^2/K
        self.A = A              # m^2
        self.Q_dot = None       # W
        
        #switchs
        self.conversao = False
        self.have_cp = False
        self.debug = debug
        self.have_EPE = False
        
        # Atualiza a informação de todas as correntes
        #Topo e Vapor nunca vão ter concentração
        self.V.x = 0
        self.S.x = 0
        
        #Entrada e Fundo são liq saturado, Topo sai vapor saturado
        self.F.Q = 0
        self.L.Q = 0
        self.V.Q = 1
        self.S.Q = 1
        #Se n for, os dados de P e T vão sobrepor essa info.
        
        #Garante que P e T de Topo e Fundo são iguais        
        if self.L.T is None and self.V.T is not None:
            self.L.T = self.V.T
        if self.V.T is None and self.L.T is not None:
            self.V.T = self.L.T
        
        # Com base nos inputs, encotras as variaveis possiveis
        self.F.atualizar()
        self.L.atualizar()
        self.V.atualizar()
        self.S.atualizar()
                
        if self.debug:
            print("Entrada")
            print(self.F)
            print("Vapor")
            print(self.S)
            print("Topo")
            print(self.V)
            print("Fundo")
            print(self.L)

        print("Inputs - OK")
            

    def solve(self):
        
        if self.have_EPE:
            self.L.T = self.L.T + self.EPE(self.L.x)
            self.V.T = self.V.T + self.EPE(self.V.x)
            self.L.atualizar()
            self.V.atualizar()
            if self.debug: print("EPE - OK")
        
        F, L, V, S = sp.symbols('F L V S')
        x_in, x_out = sp.symbols('x_in x_out')
        h_in, h_out, H_out = sp.symbols('h_in h_out H_out')
        DH_vap = sp.symbols('DH_vap')
        T_in, T_vap, T_out = sp.symbols('T_in T_vap T_out')
        U, A  = sp.symbols('U A')
        
        self.unknows_var = [F,L,V,S,x_in,x_out,
                       h_in,h_out,H_out,DH_vap,
                       T_in,T_vap,T_out,U,A]
        # Equações
        self.eqs = []
        self.eqs.append(sp.Eq(F, L + V))
        self.eqs.append(sp.Eq(F * x_in, L * x_out))
        self.eqs.append(sp.Eq(S * DH_vap + F * h_in, L * h_out + V * H_out))
        self.eqs.append(sp.Eq(S * DH_vap, U * A * (T_vap - T_out)))

        if self.F.m_dot is not None: self.eqs.append(sp.Eq(F,self.F.m_dot))
        if self.V.m_dot is not None: self.eqs.append(sp.Eq(V,self.V.m_dot))
        if self.L.m_dot is not None: self.eqs.append(sp.Eq(L,self.L.m_dot))
        if self.S.m_dot is not None: self.eqs.append(sp.Eq(S,self.S.m_dot))
        
        if self.F.x is not None: self.eqs.append(sp.Eq(x_in,self.F.x))
        if self.L.x is not None: self.eqs.append(sp.Eq(x_out,self.L.x))
        
        if self.F.T is not None: self.eqs.append(sp.Eq(T_in,self.F.T))
        if self.S.T is not None: self.eqs.append(sp.Eq(T_vap,self.S.T))
        if self.L.T is not None: self.eqs.append(sp.Eq(T_out,self.L.T))

        if self.U is not None: self.eqs.append(sp.Eq(U,self.U))
        if self.A is not None: self.eqs.append(sp.Eq(A,self.A))
        
        if self.have_cp:
            if self.F.h is not None: self.eqs.append(sp.Eq(h_in,self.cp(self.F.x)*(T_in-273.15))) 
            if self.L.h is not None:self.eqs.append(sp.Eq(h_out,self.cp(self.L.x)*(T_out-273.15)))
            #if self.V.h is not None: self.eqs.append(sp.Eq(H_out,self.cp(self.V.x)*T_out))
            
        else:
            if self.F.h is not None: self.eqs.append(sp.Eq(h_in,self.F.h)) 
            if self.L.h is not None: self.eqs.append(sp.Eq(h_out,self.L.h))        
        
        if self.V.h is not None: self.eqs.append(sp.Eq(H_out,self.V.h))
        
        if self.S.T is not None:
            self.S.Q = 0
            self.S.atualizar()
            self.h_liq = self.S.h
        
            self.S.Q = 1
            self.S.atualizar()
            self.H_vap = self.S.h
            self.DH_vap = self.H_vap - self.h_liq
            self.eqs.append(sp.Eq(DH_vap,self.DH_vap))
                    
        sol = sp.solve(self.eqs, self.unknows_var, dict=True)
        if not sol:
            print("Não foi possível resolver o sistema com os dados fornecidos.")
            return
        resultado = sol[0]
        if self.debug:
            print(resultado)
        
        self.F.m_dot = float(resultado[F])
        self.L.m_dot = float(resultado[L])
        self.V.m_dot = float(resultado[V])
        self.S.m_dot = float(resultado[S])
        
        self.F.x = float(resultado[x_in])
        self.L.x = float(resultado[x_out])
        
        self.F.h = float(resultado[h_in])
        self.L.h = float(resultado[h_out])
        self.V.h = float(resultado[H_out])
        
        if self.have_EPE is False:
            self.V.T = float(resultado[T_out])
        self.L.T = float(resultado[T_out])
        self.S.T = float(resultado[T_vap])
        self.U = float(resultado[U])
        self.A = float(resultado[A])
        
        self.Q_dot = self.U*self.A*(self.S.T - self.F.T)
       
        
    #A partir daqui é só para organizar as informações
    def format_valor(self, v):
        if isinstance(v, float):
            return f"{v:.3f}"
        else:
            return str(v)

    
    def converter_valor(self, valor, unidade):
        '''
        Entalpia em J/kg raramente aparece, kJ/kg é mais facil pra leitura
        Os outros 2 podem vir de formas diferentes
        Temperatura as vezes sai em ºC ou ºF
        
        '''
        if not isinstance(valor, (int, float)):
            return valor, unidade
        if unidade == "K":
            return valor - 273.15, "°C"
        elif unidade == "J/kg":
            return valor / 1000, "kJ/kg"
        elif unidade == "kg/s":
            return valor*3600, "kg/h"
        elif unidade == "-":
            return valor*100,"%"
        elif unidade == "W":
            return valor*3.6,"kJ/h"
        
        else:
            return valor, unidade

    def __str__(self):
        blocos = [
            {
                "Categoria": "Alimentação",
                "Dados": [
                    ("Vazão", "F_in", self.F.m_dot, "kg/s"),
                    ("Temperatura", "T_in", self.F.T, "K"),
                    ("Concentração", "x_in", self.F.x, "-"),
                    ("Entalpia", "h_in", self.F.h, "J/kg")
                ]
            },
            {
                "Categoria": "Vapor",
                "Dados": [
                    ("Vazão", "S", self.S.m_dot, "kg/s"),
                    ("Temperatura", "T_vap", self.S.T, "K"),
                    ("Pressão", "P_vap", self.S.P, "Pa"),
                    ("Var. de Ental.", "DH_vap", self.DH_vap, "J/kg")
                ]
            },
            {
                "Categoria": "Fundo",
                "Dados": [
                    ("Vazão", "L", self.L.m_dot, "kg/s"),
                    ("Temperatura", "T_out", self.L.T, "K"),
                    ("Pressão", "P_out", self.L.P, "Pa"),
                    ("Concentração", "x_out", self.L.x, "-"),
                    ("Entalpia", "h_out", self.L.h, "J/kg")
                ]
            },
            {
                "Categoria": "Topo",
                "Dados": [
                    ("Vazão", "V", self.V.m_dot, "kg/s"),
                    ("Temperatura", "T_out", self.V.T, "K"),
                    ("Pressão", "P_out", self.V.P, "Pa"),
                    ("Concentração", "y_out", 0, "-"),
                    ("Entalpia", "H_out", self.V.h, "J/kg")
                ]
            },
            {
                "Categoria": "Tanque",
                "Dados": [
                    ("Calor trocado", "Q_dot", self.Q_dot, "W"),
                    ("Coef. de T.C.", "U", self.U, "W/m^2/K"),
                    ("Área de T.T.", "A", self.A, "m^2"),
                    ("Eficiencia","V/S",self.V.m_dot/self.S.m_dot,"-")
                ]
            }
        ]

        # Cabeçalhos ajustados
        header = ["Categoria", "Propriedade", "Simbolo", "Valor", "Unidade"]
        if self.conversao:
            header += ["Valor Convertido", "Nova Unidade"]

        linha_header = " | ".join(f"{h:14}" for h in header)
        separador = "-" * len(linha_header)

        linhas = [linha_header, separador]

        for bloco in blocos:
            for prop, simb, val, unid in bloco["Dados"]:
                linha = [
                    f"{bloco['Categoria']:^14}",
                    f"{prop:^14}",
                    f"{simb:^14}",
                    f"{self.format_valor(val):^14}",
                    f"{unid:^14}"
                ]
                if self.conversao:
                    val_conv, unid_conv = self.converter_valor(val, unid)
                    linha.append(f"{self.format_valor(val_conv):^15}")
                    linha.append(f"{unid_conv:^15}")
                linhas.append(" | ".join(linha))
            linhas.append("=" * len(linha_header))

        return "\n".join(linhas)

        
    def EPE(self,x):
        '''
        Parameters
        ----------
        x : Concentração da corrente

        Returns
        -------
        EPE_val : Elevação do ponto de Ebulição
         Equação dada pelo exercício, para usa-la altere a variavel:
             self.have_EPE = True

        '''
        B = x*100
        EPE_val= 0.025*B*(30+B/(103.6-B))
        h = (1-0.3)*76
        EPE_val= EPE_val*(1-0.54*h/(229-h))
        if self.debug:
            print(B)
            print(h)
            print(EPE_val)

        return EPE_val
    
    def cp(self,x:float):
        '''
        Parameters
        ----------
        x : Concentração da corrente

        Returns
        -------
        Cp_vap : Capacidade calorifica
         Equação dada pelo exercício, para usa-la altere a variavel:
             self.have_cp = True

        '''        
        Cp_val = 1*4184
    
        return Cp_val

    
    
    
