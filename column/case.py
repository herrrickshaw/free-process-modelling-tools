"""Methylcyclohexane (MCH) recovery from toluene by extractive distillation with phenol: a two-feed, 22-stage column.

Specification and Aspen Plus answers: facts taken from AspenTech's "Getting Started Building and Running a Process Model" (2006.5), chapters 2 and 3.
Stages count from the top, condenser = 1, reboiler = 22. "Above stage n" is modelled as liquid joining stage n.
"""
LB = 453.59237 / 3600                                       # lbmol/h to mol/s
PSI = 6894.757293
IDS = ("MCH", "Toluene", "Phenol")
N, FEED_STAGE, SOLVENT_STAGE, REFLUX = 22, 14, 7, 8.0
D = 200 * LB
FEED = (200 * LB, 200 * LB, 0.0)
T_FEED = (220 - 32) / 1.8 + 273.15
P_FEED, P_TOP, P_BOT = 20 * PSI, 16 * PSI, 20.2 * PSI
P = [P_TOP + (P_BOT - P_TOP) * i / (N - 1) for i in range(N)]  # linear profile between the two given pressures
PHENOL = (1200, 1300, 1400, 1500, 1600, 1700, 1800, 1900, 2000)   # lbmol/h
ASPEN = (0.97257198, 0.9753479, 0.97769849, 0.97970757, 0.98143328, 0.98292353, 0.98421708, 0.98534612, 0.98633569)   # MCH mole fraction in the distillate
ASPEN_BASE = dict(toluene=0.0261, phenol=0.00131, T_top_C=103.778)
