import numpy as np

def reso_kstar_value(M_R, m):
    M_R = np.asarray(M_R, dtype=float)
    a = M_R**2
    b = m**2
    c = m**2
    lam = a**2 + b**2 + c**2 - 2*a*b - 2*a*c - 2*b*c
    return np.sqrt(lam) / (2 * M_R)

# Esempio d'uso
M_R_array = np.array([497.611, 770, 782])  # MeV
m = 	139.57 #MeV

k_star_values = reso_kstar_value(M_R_array, m)
print(k_star_values)