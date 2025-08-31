# -*- coding: utf-8 -*-
"""
Módulo para cálculo de escoamento interno em tubulações

Este módulo implementa métodos para cálculo de perda de carga e 
vazão em escoamento interno através da equação de Darcy-Weisbach
e correlação de Colebrook-White.

Classes:
    escoamento_interno: Calcula propriedades de escoamento em tubulações

Exemplos:
    >>> from escoamento_interno import escoamento_interno
    >>> fluido = escoamento_interno(name='water', T=293.15, P=101325)
    >>> resultado = fluido.calcular_perda_carga(L=[10, 5], D=[0.1, 0.08], 
    ...                                         rugosidade_relativa=[0.0001, 0.00015], 
    ...                                         velocidade_entrada=2.0)
"""

from dataclasses import dataclass
from typing import Optional, List, Dict
import CoolProp.CoolProp as CP
import numpy as np
import pandas as pd



class EscoamentoInterno:
    """
    Classe para cálculo de propriedades de escoamento interno em tubulações.
    
    Atributos:
        name (str): Nome do fluido (padrão: 'water')
        T (float): Temperatura em Kelvin
        P (float): Pressão em Pascal
        rho (float): Densidade do fluido em kg/m³
        mu (float): Viscosidade dinâmica em Pa·s
        v (float): Viscosidade cinemática em m²/s
        
    Métodos:
        calcular_numero_reynolds(diametro, velocidade)
        calcular_fator_atrito(reynolds, rugosidade_relativa)
        calcular_perda_carga(comprimentos, diametros, rugosidades_relativas, velocidade_entrada)
        calcular_vazao(comprimentos, diametros, rugosidades_relativas, perda_carga_total, perda_carga_localizada=0)
    """
    
    def __init__(self, name: str = None, T: float = None, P: float = None, 
                 rho: float = None, mu: float = None, v: float = None, 
                 display: bool = False):
        """
        Inicializa as propriedades do fluido para cálculos de escoamento.
        
        Parâmetros:
            name (str): Nome do fluido (ex: 'water', 'air')
            T (float): Temperatura em Kelvin
            P (float): Pressão em Pascal
            rho (float): Densidade do fluido em kg/m³
            mu (float): Viscosidade dinâmica em Pa·s
            v (float): Viscosidade cinemática em m²/s
            display (bool): Se True, exibe informações detalhadas (padrão: False)
        
        Nota:
            Pode-se fornecer either (nome_fluido, temperatura, pressao) OR 
            (densidade, viscosidade_cinemática) para definir as propriedades do fluido.
        """
        self.name = name
        self.T = T
        self.P = P
        self.rho = rho
        self.mu = mu
        self.v = v

        self.display = display
        
        # Constantes
        self.g = 9.81  # m/s²
        self.pi = np.pi
        
        # Validar entradas
        self.validar_parametros()
        
        # Dados da tubulação
        self.dados_tubulacao = {
            "comprimento": [],
            "diametro": [],
            "rugosidade_relativa": [],
            "velocidade": [],
            "vazao": [],
            "Nº de reynolds": [],
            "fator_atrito": []
        }
        
        self.exibir_propriedades_fluido()
    
    def validar_parametros(self):
        """Valida os parâmetros de entrada fornecidos."""
        # Verificar se temos informações suficientes para definir o fluido
        if (self.name is not None and self.T is not None and self.P is not None):
            # Usaremos CoolProp para obter propriedades
            self.v = CP.PropsSI('viscosity','T',self.T,'P',self.P,self.name)
            self.rho = CP.PropsSI('D','T',self.T,'P',self.P,self.name)
            pass
        elif (self.rho is not None and self.mu is not None):
            # Usaremos valores fornecidos diretamente
            self.v = self.mu/self.rho
            pass
        elif (self.rho is not None and self.v is not None):
            self.mu = self.v*self.rho
        else:
            raise ValueError("Forneça either (nome_fluido, temperatura, pressao) OR (densidade, viscosidade_dinamica)")
    
    def exibir_propriedades_fluido(self):
        """Exibe as propriedades do fluido de forma formatada."""
        print(f"Fluido: {self.name or 'Propriedades fornecidas diretamente'}")
        if self.T:
            print(f"Temperatura: {self.T} [K]")
        if self.P:
            print(f"Pressão: {self.P} [Pa]")
        print(f"Densidade: {self.rho:.3f} [kg/m³]")
        print(f"Viscosidade dinâmica: {self.mu:.3e} Pa·s")
        print(f"Viscosidade cinemática: {self.v:.3e} m²/s")
    
    def calcular_numero_reynolds(self, D: float, u: float) -> float:
        """
        Calcula o número de Reynolds para o escoamento.
        
        Parâmetros:
            D (float): Diâmetro da tubulação em metros
            u (float): Velocidade do escoamento em m/s
            
        Retorna:
            float: Número de Reynolds (adimensional)
        """
        Re = u * D / self.v
        return Re
    
    def calcular_fator_atrito(self, Re: float, E_div_D: float) -> float:
        """
        Calcula o fator de atrito usando a correlação de Colebrook-White.
        
        Parâmetros:
            Re (float): Número de Reynolds
            E_div_D (float): Rugosidade relativa (ε/D)
            
        Retorna:
           f (float): Fator de atrito (adimensional)
        """
        #funçao de Colebrook
        def Co(f): 
            CO = (1/np.sqrt(f)) + 2 * np.log10(E_div_D/3.7 + 2.51/Re/np.sqrt(f))
            return CO
        
        # Regime laminar (Re < 2300)
        if Re < 2300:
            return 64 / Re
        else:
            # Regime turbulento (Re ≥ 2300)
            # Usar formula de Swamee-Jain como chute inicial
            f_i = 0.25 * (np.log10((E_div_D)/3.7 + 5.74/(Re)**0.9))**(-2)
            
            # Refinar usando método de Newton-Raphson
            tolerancia = 1e-6
            delta_f = 1.0
            iteracao = 0
            max_iteracoes = 1000
            
            while delta_f > tolerancia and iteracao < max_iteracoes:
                
                #derivada da função de Colebrook
                dCo = (Co(f_i+delta_f) - Co(f_i))/delta_f
                
                #Newton-Rapson
                f_novo = f_i - Co(f_i)/dCo
                
                delta_f = abs(f_novo - f_i)
                f_i = f_novo
                iteracao += 1
            
            if self.display:
                print(f"Fator de atrito calculado em {iteracao} iterações: {f_i:.6f}")
                
            return f_i
        
    def calcular_perda_carga(self, Ls: List[float], Ds: List[float], 
                            E_div_Ds: List[float], L_eqs: List[float],
                            Q: float) -> float:
        """
        Calcula a perda de carga total para um sistema de tubulações em série.
        
        Parâmetros:
            Ls (List[float]): Lista de comprimentos de cada trecho (m)
            Ds (List[float]): Lista de diâmetros de cada trecho (m)
            E_div_Ds (List[float]): Lista de rugosidades relativas de cada trecho (ε/D)
            perda_carga_localizada (float): Perda de carga localizada (m)
            Q (float): Vazão do sistema (m^3/s)
            
        Retorna:
            perd_carga_total (float): Perda de carga em função da vazão
        """
        perda_carga_total = 0
        
        # Calcular para cada trecho
        for i, (L, D, E_div_D,K) in enumerate(zip(Ls, Ds, E_div_Ds,L_eqs)):
            # Calcular velocidade neste trecho
            u = Q / (self.pi * D**2/4)
            # Calcular número de Reynolds
            Re = self.calcular_numero_reynolds(D, u)
            
            # Calcular fator de atrito
            fator_atrito = self.calcular_fator_atrito(Re, E_div_D)
            
            # Calcular perda de carga neste trecho
            perda_trecho = u**2/(2*self.g) *(fator_atrito*L/D + K)
            perda_carga_total += perda_trecho
        return perda_carga_total
        
    def _encontrar_perda_carga(self, Ls: List[float], Ds: List[float], 
                            E_div_Ds: List[float],L_eqs: List[float],
                            Q: float) -> Dict[str, any]:
        """
        Calcula a perda de carga total para um sistema de tubulações em série.
        
        Parâmetros:
            Ls (List[float]): Lista de comprimentos de cada trecho (m)
            Ds (List[float]): Lista de diâmetros de cada trecho (m)
            E_div_Ds (List[float]): Lista de rugosidades relativas de cada trecho (ε/D)
            Q (float): Vazão do sistema (m^3/s)
            perda_carga_localizada (float): Perda de carga localizada (m)
            
        Retorna:
            Dict[str, any]: Dicionário com resultados detalhados do cálculo
        """
        # Validar entradas
        self.validar_listas(Ls, Ds, E_div_Ds)
        perda_carga_total = 0
        resultados_trechos = []
        
        
        
        # Calcular para cada trecho
        for i, (L, D, E_div_D,K) in enumerate(zip(Ls, Ds, E_div_Ds,L_eqs)):
            # Calcular velocidade neste trecho
            u = Q / (self.pi * D**2/4)
            
            # Calcular número de Reynolds
            Re = self.calcular_numero_reynolds(D, u)
            
            # Calcular fator de atrito
            fator_atrito = self.calcular_fator_atrito(Re, E_div_D)
            
            # Calcular perda de carga neste trecho
            perda_trecho = u**2/(2*self.g) *(fator_atrito*L/D + K)
            perda_carga_total += perda_trecho
            
            # Armazenar resultados do trecho
            resultados_trechos.append({
                "trecho": i+1,
                "L [m]": L,
                "D [m]": D,
                "ε/D": E_div_D,
                "u [m/s]": u,
                "Nº de Re": Re,
                "fator_atrito": fator_atrito,
                "perda_carga [m]": perda_trecho
            })
        
        # Calcular queda de pressão
        queda_pressao = perda_carga_total * self.rho * self.g
        
        # Preparar resultados
        resultados = {
            "vazao": Q,
            "perda_carga_total": perda_carga_total,
            "queda_pressao": queda_pressao,
            "resultados_trechos": resultados_trechos,
            "resumo_dataframe": pd.DataFrame(resultados_trechos)
        }
        
        # Exibir resultados se verbose
        self.exibir_resultados(resultados)
            
        return resultados
    
    def _encontrar_vazao(self, Ls: List[float], Ds: List[float], 
                            E_div_Ds: List[float], L_eqs: List[float],
                            Q_guess: float, perda_carga: float):
    
        """
        Calcula vazão para um sistema de tubulações em série.
        
        Parâmetros:
            comprimentos (List[float]): Lista de comprimentos de cada trecho (m)
            diametros (List[float]): Lista de diâmetros de cada trecho (m)
            rugosidades_relativas (List[float]): Lista de rugosidades relativas de cada trecho (ε/D)
            velocidade_chute (float): Chute inical para velocidade de entrada no primeiro trecho (m/s)
            comprimentos_equivalentes (float): acidentes ao longo da tubulação (m)
            
        Retorna:
            Dict[str, any]: Dicionário com resultados detalhados do cálculo
        """
        # Validar entradas
        self.validar_listas(Ls, Ds, E_div_Ds)
        
        #Equação da perda de carga transformada em função
        def H(Q):
            h = self.calcular_perda_carga(Ls, Ds, E_div_Ds, L_eqs, Q)
            h = h - perda_carga
            return h
        

        # Método de Newton-Raphson
        Q_i = Q_guess
        tolerancia = 1e-6
        delta_Q = 1.0
        iteracao = 0
        max_iteracoes = 1000
        
        while delta_Q > tolerancia and iteracao < max_iteracoes:
            #derivada da função de Colebrook
            dH = (H(Q_i+delta_Q) - H(Q_i))/delta_Q
            
            #Newton-Rapson
            Q_novo = Q_i - H(Q_i)/dH
            
            delta_Q = abs(Q_novo - Q_i)
            Q_i = Q_novo
            iteracao += 1
            #print(Q_i)
        Q = Q_i
        
        if self.display:
            print(f"Vazão calculada em {iteracao} iterações: {Q:.6f}")
            
        self._encontrar_perda_carga(Ls,Ds,E_div_Ds,L_eqs,Q)
  
    
    
    def validar_listas(self, comprimentos, diametros, rugosidades_relativas):
        """Valida se as listas de entrada têm o mesmo comprimento."""
        if not (len(comprimentos) == len(diametros) == len(rugosidades_relativas)):
            raise ValueError("As listas de comprimentos, diâmetros e rugosidades relativas devem ter o mesmo tamanho")
        
        if any(l <= 0 for l in comprimentos):
            raise ValueError("Comprimentos devem ser positivos")
        
        if any(d <= 0 for d in diametros):
            raise ValueError("Diâmetros devem ser positivos")
        
        if any(ed < 0 for ed in rugosidades_relativas):
            raise ValueError("Rugosidades relativas não podem ser negativas")
    
    def exibir_resultados(self, resultados):
        """Exibe os resultados de forma formatada e compreensível."""
        print("="*50)
        print("RESULTADOS DO CÁLCULO DE PERDA DE CARGA")
        print("="*50)
        print(f"Vazão (Q): {resultados['vazao']:.6f} m³/s")
        print(f"Perda de carga total: {resultados['perda_carga_total']:.3f} m")
        print(f"Queda de pressão: {resultados['queda_pressao']:.3f} Pa")
        print("")
        print("DETALHES POR TRECHO:")
        print("="*50)
        print(resultados['resumo_dataframe'].to_string(index=False))
        
  

#WHITE, Frank M. Mecânica dos fluidos. 8. ed. Porto Alegre: ArtMed, 2018. E-book. p.365. ISBN 9788580556070. Disponível em: https://app.minhabiblioteca.com.br/reader/books/9788580556070/. Acesso em: 28 ago. 2025.
# Criar instância do escoamento
ex_6_9 = EscoamentoInterno(name = 'water', rho = 950,
                           v = 2e-5, display=False)

resultados = ex_6_9._encontrar_vazao(
    Ls = [100], Ds = [30e-2],E_div_Ds = [0.0002],
    L_eqs = [0],Q_guess = 0.1, perda_carga = 8)

