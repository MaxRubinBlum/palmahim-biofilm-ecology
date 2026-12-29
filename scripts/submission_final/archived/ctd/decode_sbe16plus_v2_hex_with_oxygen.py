#!/usr/bin/env python3
from __future__ import annotations
import argparse, math, re
from datetime import datetime, timedelta, timezone
from pathlib import Path
import xml.etree.ElementTree as ET
import pandas as pd
import matplotlib.pyplot as plt

HEX_RE = re.compile(r"^[0-9A-Fa-f]+$")

def f(root, path: str) -> float:
    node = root.find('.//' + path)
    if node is None or node.text is None:
        raise KeyError(f"Missing XMLCON value: {path}")
    return float(node.text.strip())

def parse_header_start_and_interval(hex_text: str):
    start = None
    interval = 60.0
    for line in hex_text.splitlines():
        if line.startswith('* System UTC'):
            s = line.split('=', 1)[1].strip()
            start = datetime.strptime(s, "%b %d %Y %H:%M:%S").replace(tzinfo=timezone.utc)
        if line.startswith('* Real-Time Sample Interval'):
            interval = float(line.split('=', 1)[1].split()[0])
        if line.strip() == '*END*':
            break
    return start, interval

def extract_records(hex_text: str):
    records=[]; after=False
    for line in hex_text.splitlines():
        s=line.strip()
        if s=='*END*': after=True; continue
        if after and len(s)==34 and HEX_RE.match(s): records.append(s.upper())
    return records

def salinity_pss78(C_S_m: float, T: float, P: float) -> float:
    # UNESCO 1983 / PSS-78. C in S/m. R = C(S,T,P) / C(35,15,0), where C(35,15,0)=42.914 mS/cm = 4.2914 S/m.
    C3515 = 4.2914
    R = C_S_m / C3515
    # Pressure correction Rp; P in dbar, T IPTS-68 is close enough here for CTD-level precision.
    e1,e2,e3 = 2.070e-5, -6.370e-10, 3.989e-15
    d1,d2,d3,d4 = 3.426e-2, 4.464e-4, 4.215e-1, -3.107e-3
    Rp = 1 + (P*(e1 + e2*P + e3*P*P)) / (1 + d1*T + d2*T*T + (d3 + d4*T)*R)
    rT = (0.6766097 + 0.0200564*T + 0.0001104259*T*T - 6.9698e-7*T**3 + 1.0031e-9*T**4)
    Rt = R / (Rp * rT)
    if Rt < 0: return float('nan')
    x = math.sqrt(Rt)
    a0,a1,a2,a3,a4,a5 = 0.0080, -0.1692, 25.3851, 14.0941, -7.0261, 2.7081
    b0,b1,b2,b3,b4,b5 = 0.0005, -0.0056, -0.0066, -0.0375, 0.0636, -0.0144
    k = 0.0162
    S = a0 + a1*x + a2*Rt + a3*Rt*x + a4*Rt**2 + a5*Rt**2*x
    deltaS = ((T-15)/(1+k*(T-15))) * (b0 + b1*x + b2*Rt + b3*Rt*x + b4*Rt**2 + b5*Rt**2*x)
    return S + deltaS

def oxygen_solubility_ml_L(T: float, S: float) -> float:
    # Garcia and Gordon 1992 oxygen solubility, ml/L form used by Sea-Bird.
    Ts = math.log((298.15 - T) / (273.15 + T))
    A0,A1,A2,A3,A4,A5 = 2.00907, 3.22014, 4.05010, 4.94457, -0.256847, 3.88767
    B0,B1,B2,B3 = -0.00624523, -0.00737614, -0.0103410, -0.00817083
    C0 = -4.88682e-7
    lnC = A0 + A1*Ts + A2*Ts**2 + A3*Ts**3 + A4*Ts**4 + A5*Ts**5 + S*(B0+B1*Ts+B2*Ts**2+B3*Ts**3) + C0*S*S
    return math.exp(lnC)

def make_converters(root):
    A0=f(root,'TemperatureSensor/A0'); A1=f(root,'TemperatureSensor/A1'); A2=f(root,'TemperatureSensor/A2'); A3=f(root,'TemperatureSensor/A3')
    G=f(root,"ConductivitySensor/Coefficients[@equation='1']/G"); H=f(root,"ConductivitySensor/Coefficients[@equation='1']/H"); I=f(root,"ConductivitySensor/Coefficients[@equation='1']/I"); J=f(root,"ConductivitySensor/Coefficients[@equation='1']/J")
    CTcor=f(root,"ConductivitySensor/Coefficients[@equation='1']/CTcor"); CPcor=f(root,"ConductivitySensor/Coefficients[@equation='1']/CPcor")
    PA0=f(root,'PressureSensor/PA0'); PA1=f(root,'PressureSensor/PA1'); PA2=f(root,'PressureSensor/PA2')
    PTEMPA0=f(root,'PressureSensor/PTEMPA0'); PTEMPA1=f(root,'PressureSensor/PTEMPA1'); PTEMPA2=f(root,'PressureSensor/PTEMPA2')
    PTCA0=f(root,'PressureSensor/PTCA0'); PTCA1=f(root,'PressureSensor/PTCA1'); PTCA2=f(root,'PressureSensor/PTCA2')
    PTCB0=f(root,'PressureSensor/PTCB0'); PTCB1=f(root,'PressureSensor/PTCB1'); PTCB2=f(root,'PressureSensor/PTCB2')
    Soc=f(root,"OxygenSensor/CalibrationCoefficients[@equation='1']/Soc"); Voffset=f(root,"OxygenSensor/CalibrationCoefficients[@equation='1']/offset")
    OA=f(root,"OxygenSensor/CalibrationCoefficients[@equation='1']/A"); OB=f(root,"OxygenSensor/CalibrationCoefficients[@equation='1']/B"); OC=f(root,"OxygenSensor/CalibrationCoefficients[@equation='1']/C")
    E=f(root,"OxygenSensor/CalibrationCoefficients[@equation='1']/E"); Tau20=f(root,"OxygenSensor/CalibrationCoefficients[@equation='1']/Tau20")
    D1=f(root,"OxygenSensor/CalibrationCoefficients[@equation='1']/D1"); D2=f(root,"OxygenSensor/CalibrationCoefficients[@equation='1']/D2")
    def temp(h):
        tdec=int(h,16); mv=(tdec-524288)/1.6e7
        R=(mv*2.900e9 + 1.024e8)/(2.048e4 - mv*2.0e5)
        lnR=math.log(R)
        return 1/(A0+A1*lnR+A2*lnR**2+A3*lnR**3)-273.15
    def pressure(phex,thex):
        pdec=int(phex,16); tv=int(thex,16)/13107.0
        tt=PTEMPA0+PTEMPA1*tv+PTEMPA2*tv*tv
        x=pdec-PTCA0-PTCA1*tt-PTCA2*tt*tt
        n=x*PTCB0/(PTCB0+PTCB1*tt+PTCB2*tt*tt)
        psia=PA0+PA1*n+PA2*n*n
        dbar=psia*0.689475729-10.1325
        return dbar, psia, tt, tv
    def cond(chex,T,P):
        cdec=int(chex,16); fkHz=(cdec/256.0)/1000.0
        return (G+H*fkHz**2+I*fkHz**3+J*fkHz**4)/(1+CTcor*T+CPcor*P)
    def oxygen(V,T,S,P,dVdt=0.0):
        # Sea-Bird SBE43 2007 equation. Dynamic term can be omitted by using dVdt=0.
        tau=Tau20*math.exp(D1*P + D2*(T-20.0))
        Oxsol=oxygen_solubility_ml_L(T,S)
        factor=(1+OA*T+OB*T*T+OC*T**3)*math.exp(E*P/(T+273.15))
        ml_L=Soc*((V+Voffset)+tau*dVdt)*Oxsol*factor
        return ml_L, tau, Oxsol
    return temp, pressure, cond, oxygen

def decode(hex_path: Path, xmlcon_path: Path) -> pd.DataFrame:
    hex_text=hex_path.read_text(errors='replace')
    start, interval=parse_header_start_and_interval(hex_text)
    records=extract_records(hex_text)
    root=ET.parse(xmlcon_path).getroot()
    temp, pressure, cond, oxygen=make_converters(root)
    rows=[]
    prev_V=None
    for i,rec in enumerate(records):
        t_hex,c_hex,p_hex,pt_hex,oxy_hex,tail=rec[:6],rec[6:12],rec[12:18],rec[18:22],rec[22:26],rec[26:34]
        T=temp(t_hex); P,psia,pthC,pthV=pressure(p_hex,pt_hex); C=cond(c_hex,T,P)
        S=salinity_pss78(C,T,P)
        V=int(oxy_hex,16)/13107.0
        dVdt=0.0 if prev_V is None else (V-prev_V)/interval
        ml_no_tau,tau,oxsol=oxygen(V,T,S,P,0.0)
        ml_tau,_,_=oxygen(V,T,S,P,dVdt)
        ts=start+timedelta(seconds=interval*i) if start else None
        rows.append({'scan':i,'datetime_utc_from_header_interval':ts.isoformat() if ts else '',
                     'temperature_C':T,'conductivity_S_m':C,'salinity_PSS78':S,'pressure_dbar':P,
                     'pressure_psia':psia,'pressure_thermistor_C':pthC,'pressure_thermistor_V':pthV,
                     'oxygen_voltage_V':V,'oxygen_solubility_ml_L':oxsol,'oxygen_tau_seconds':tau,'oxygen_dVdt_V_s':dVdt,
                     'oxygen_ml_L_no_tau':ml_no_tau,'oxygen_umol_L_no_tau':ml_no_tau*44.6596,
                     'oxygen_ml_L_tau_corrected':ml_tau,'oxygen_umol_L_tau_corrected':ml_tau*44.6596,
                     'raw_tail_hex':tail,'raw_hex':rec})
        prev_V=V
    return pd.DataFrame(rows)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('hex_file', type=Path); ap.add_argument('xmlcon_file', type=Path)
    ap.add_argument('-o','--output',type=Path,default=Path('decoded_sbe16plus_oxygen.csv'))
    args=ap.parse_args()
    df=decode(args.hex_file,args.xmlcon_file)
    df.to_csv(args.output,index=False)
    print(f'Wrote {len(df)} records to {args.output}')
    print(df[['temperature_C','salinity_PSS78','pressure_dbar','oxygen_voltage_V','oxygen_umol_L_no_tau','oxygen_umol_L_tau_corrected']].describe())

if __name__=='__main__': main()
