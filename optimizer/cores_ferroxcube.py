"""Core data copied from Ferroxcube 'Product specifications' sheets (2016), saved in
the Ferroxcube datasheets. Window width = (B_min - C)/2 using the sheet's B min (conservative).
E38 B only has a Min value on the sheet (30.23). Pv = datasheet max W/set @100kHz,200mT,100C for 3C97 (120C col).
"""
CORES = {
 "E38/8/25": dict(Ae=194e-6, Ve=10200e-9, le=52.4e-3, C=7.60e-3, F=25.4e-3, B_min=30.23e-3, win_h=4.45e-3, A=38.10e-3, AL_3C97_ungapped=9600e-9, Pv100_200=4.9),
 "E43/10/28":dict(Ae=229e-6, Ve=13900e-9, le=61.1e-3, C=8.10e-3, F=27.9e-3, B_min=34.70e-3, win_h=5.40e-3, A=43.20e-3, AL_3C97_ungapped=9700e-9, Pv100_200=6.7),
 "E58/11/38":dict(Ae=308e-6, Ve=24600e-9, le=80.6e-3, C=8.10e-3, F=38.1e-3, B_min=50.00e-3, win_h=6.50e-3, A=58.40e-3, AL_3C97_ungapped=10330e-9,Pv100_200=12.0),
 "E64/10/50":dict(Ae=519e-6, Ve=40700e-9, le=79.9e-3, C=10.2e-3, F=50.8e-3, B_min=52.70e-3, win_h=5.10e-3, A=64.00e-3, AL_3C97_ungapped=17000e-9,Pv100_200=20.0),
}
for k,c in CORES.items(): c["win_w"]=(c["B_min"]-c["C"])/2
