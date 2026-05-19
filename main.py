import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import PchipInterpolator

# 1. DATA

xB = np.array([0.0601, 0.0654, 0.0732, 0.090, 0.1047, 0.1103])
xC = np.array([0.0, 0.0219, 0.4866, 0.664, 0.7923, 0.8897])

yB = np.array([0.94, 0.918, 0.88, 0.851, 0.8276, 0.8246])
yC = np.array([0.0, 0.03, 0.084, 0.1305, 0.1655, 0.1754])


# 2. SYSTEM

F_mass = 1000
xF_C = 0.5
xF_B = 0.0

S_mass = 800
yS_C = 0.005
yS_B = 1 - yS_C

M_mass = F_mass + S_mass

zB = (F_mass * xF_B + S_mass * yS_B) / M_mass
zC = (F_mass * xF_C + S_mass * yS_C) / M_mass

# 3. FIND EXACT TIE LINE

best_err = 1e9

for i in range(len(xB)-1):
    for t in np.linspace(0,1,200):

        xB_i = xB[i]*(1-t) + xB[i+1]*t
        xC_i = xC[i]*(1-t) + xC[i+1]*t

        yB_i = yB[i]*(1-t) + yB[i+1]*t
        yC_i = yC[i]*(1-t) + yC[i+1]*t

        if abs(yB_i - xB_i) > 1e-6:
            slope = (yC_i - xC_i) / (yB_i - xB_i)
            pred = xC_i + slope * (zB - xB_i)
            err = abs(pred - zC)

            if err < best_err:
                best_err = err
                R = (xB_i, xC_i)
                E = (yB_i, yC_i)

print("\nMixture M:", (round(zB,4), round(zC,4)))
print("Raffinate R:", tuple(round(v,4) for v in R))
print("Extract E:", tuple(round(v,4) for v in E))


# 4. LENGTHS RM and ME


def distance(p1, p2):
    return ((p1[0]-p2[0])**2 + (p1[1]-p2[1])**2)**0.5

RM = distance(R, (zB, zC))
ME = distance((zB, zC), E)

print("\nLength RM =", round(RM,4))
print("Length ME =", round(ME,4))


# 5. BINODAL CURVE

B_all = list(xB) + list(yB[::-1])
C_all = list(xC) + list(yC[::-1])

B_all = np.array(B_all)
C_all = np.array(C_all)

sorted_pairs = sorted(zip(B_all, C_all))
B_all, C_all = zip(*sorted_pairs)

B_all = np.array(B_all)
C_all = np.array(C_all)

pchip_all = PchipInterpolator(B_all, C_all)
B_smooth = np.linspace(min(B_all), max(B_all), 400)
C_smooth = pchip_all(B_smooth)


# 6. yc vs xc


sorted_pairs = sorted(zip(xC, yC))
xc_sorted, yc_sorted = zip(*sorted_pairs)

xc_sorted = np.array(xc_sorted)
yc_sorted = np.array(yc_sorted)

pchip_eq = PchipInterpolator(xc_sorted, yc_sorted)
xc_smooth = np.linspace(min(xc_sorted), max(xc_sorted), 200)
yc_smooth = pchip_eq(xc_smooth)



# 7. PLOTTING

fig, (ax1, ax2) = plt.subplots(1,2, figsize=(14,6))

# ---- LEFT GRAPH ----
ax1.plot(B_smooth, C_smooth, 'k')

ax1.scatter(xB, xC)
ax1.scatter(yB, yC)

# tie lines
for i in range(len(xB)):
    ax1.plot([xB[i], yB[i]], [xC[i], yC[i]], 'gray')

# F, S, M
ax1.scatter(xF_B, xF_C)
ax1.text(xF_B, xF_C, 'F')

ax1.scatter(yS_B, yS_C)
ax1.text(yS_B, yS_C, 'S')

ax1.scatter(zB, zC)
ax1.text(zB, zC, 'M')

# R & E
ax1.scatter(R[0], R[1], color='green')
ax1.text(R[0], R[1], f'R{tuple(round(v,3) for v in R)}')

ax1.scatter(E[0], E[1], color='red')
ax1.text(E[0], E[1], f'E{tuple(round(v,3) for v in E)}')

# tie line through R-E
ax1.plot([R[0], E[0]], [R[1], E[1]], 'g', linewidth=3)

# scale
ax1.set_xlim(0,1)
ax1.set_ylim(0,1)
ax1.set_aspect('equal')

ax1.set_title("LLE Diagram")
ax1.grid()


# ---- RIGHT GRAPH ----
ax2.scatter(xC, yC)
ax2.plot(xc_smooth, yc_smooth, 'r')

# projection of R-E
ax2.scatter(R[1], E[1], color='green')
ax2.text(R[1], E[1], f'({round(R[1],3)}, {round(E[1],3)})')

# helper lines
ax2.plot([R[1], R[1]], [0, E[1]], 'g--')
ax2.plot([0, R[1]], [E[1], E[1]], 'g--')

# y=x
ax2.plot([0,1],[0,1],'k--')

ax2.set_xlim(0,1)
ax2.set_ylim(0,1)
ax2.set_aspect('equal')

ax2.set_title("yC vs xC")
ax2.grid()


plt.tight_layout()
plt.show()
