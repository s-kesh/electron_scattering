import sys
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as tck
from scipy import constants
from scipy.optimize import curve_fit

# Get Radius and photon energy from command line

#RAD = int(sys.argv[1])
#ENE = float(sys.argv[2])
# savetemp = "_%05d" %RAD + "_%.2f" %ENE + ".png"
# results = "/var/home/keshav/Phd/eHe_scattering_simulation/results/"

RAD = 115
ENE = 44
savetemp = ".png"
results = "./results/"

#idata = np.loadtxt(results + "ivel_" + "%05d" %RAD +"_" + "%.2f" %ENE + ".dat").T
#data = np.loadtxt(results + "vel_" + "%05d" %RAD +"_" + "%.2f" %ENE + ".dat").T
#ipos = np.loadtxt(results + "ipos_" + "%05d" %RAD +"_" + "%.2f" %ENE + ".dat").T

idata = np.loadtxt(results + "ivel.dat").T
data = np.loadtxt(results + "vel.dat").T
ipos = np.loadtxt(results + "ipos.dat").T


vx = data[0]
vy = data[1]
vz = data[2]
v = np.sqrt(vx**2 + vy**2 + vz**2)

ivx = idata[0]
ivy = idata[1]
ivz = idata[2]
iv = np.sqrt(ivx**2 + ivy**2 + ivz**2)

x = ipos[0]
y = ipos[1]
z = ipos[2]
r = np.sqrt(x**2 + y**2 + z**2)

vx = vx / v
vy = vy / v
vz = vz / v
phi = np.arctan2(vy, vx)
theta = np.arccos(vz)

ivx = ivx / iv
ivy = ivy / iv
ivz = ivz / iv
iphi = np.arctan2(ivy, ivx)
itheta = np.arccos(ivz)

x = x
y = y
z = z
pphi = np.arctan2(y, x)
ptheta = np.arccos(z / r)


# Statistic on Intial Position of electron

fig, ax = plt.subplots(1, 2, figsize = (20, 6))
ax.flatten()[0].hist(ptheta, bins=50)
ax.flatten()[0].set_xlabel("θ")
ax.flatten()[0].set_ylabel("Counts")
labels = ['$0$', r'$\pi/4$', r'$\pi/2$', r'$3\pi/4$', r'$\pi$']
ax.flatten()[0].set_xlim(0, np.pi)
ax.flatten()[0].set_xticks(np.arange(0, np.pi+0.01, np.pi/4))
ax.flatten()[0].set_xticklabels(labels)

ax.flatten()[1].hist(pphi, bins=50)
ax.flatten()[1].set_xlabel("φ")
ax.flatten()[1].set_ylabel("Counts")
labels = [r'$\pi$', r'$3\pi/4$', r'$pi/2$', r'$\pi/4$', '$0$', r'$\pi/4$', r'$\pi/2$', r'$3\pi/4$', r'$\pi$']
ax.flatten()[1].set_xlim(-np.pi, np.pi)
ax.flatten()[1].set_xticks(np.arange(-np.pi, np.pi+0.01, np.pi/4))
ax.flatten()[1].set_xticklabels(labels)

fig.suptitle("Angle Statistic for initial position \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")
plt.savefig(results + "ipos_ang" + savetemp)





fig, ax = plt.subplots(1, 4, figsize = (30, 6))
ax.flatten()[0].hist(x/10, bins=50)
ax.flatten()[0].set_xlabel("x (nm)")
ax.flatten()[0].set_ylabel("Counts")
ax.flatten()[1].hist(y/10, bins=50)
ax.flatten()[1].set_xlabel("y (nm)")
ax.flatten()[1].set_ylabel("Counts")
ax.flatten()[2].hist(z/10, bins=50)
ax.flatten()[2].set_xlabel("z (nm)")
ax.flatten()[2].set_ylabel("Counts")
ax.flatten()[3].hist(r/10, bins=50)
ax.flatten()[3].set_xlabel("r (nm)")
ax.flatten()[3].set_ylabel("Counts")

fig.suptitle("Statistic for initial position \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")

plt.savefig(results + "ipos_cart" + savetemp)



temp = int(RAD) + int(RAD) * 0.25
fig, ax = plt.subplots(1, 3, figsize = (20, 6))
xbins = np.linspace(-1 * temp, temp, 50)

ax.flatten()[0].hist2d(x, z, bins=(xbins, xbins))
ax.flatten()[0].set_xlabel("x")
ax.flatten()[0].set_ylabel("z")

ax.flatten()[1].hist2d(y, z, bins=(xbins, xbins))
ax.flatten()[1].set_xlabel("y")
ax.flatten()[1].set_ylabel("z")

ax.flatten()[2].hist2d(x, y, bins=(xbins, xbins))
ax.flatten()[2].set_xlabel("x")
ax.flatten()[2].set_ylabel("y")

fig.suptitle("Binned projections of intial position on different 2d surfaces \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")

plt.savefig(results + "ipos_proj" + savetemp)


# Analysis on Intial Velocity of electron
# It should has β = 2

fig, ax = plt.subplots(1, 2, figsize = (20, 6))
ax.flatten()[0].hist(itheta, bins=50)
ax.flatten()[0].set_xlabel("θ")
ax.flatten()[0].set_ylabel("Counts")
labels = ['$0$', r'$\pi/4$', r'$\pi/2$', r'$3\pi/4$', r'$\pi$']
ax.flatten()[0].set_xlim(0, np.pi)
ax.flatten()[0].set_xticks(np.arange(0, np.pi+0.01, np.pi/4))
ax.flatten()[0].set_xticklabels(labels)

xx = np.linspace(0, np.pi, 50)
yy = 1.5 * len(itheta)  * (np.pi / 50) * np.sin(xx) * np.cos(xx)**2
ax.flatten()[0].plot(xx, yy)

ax.flatten()[1].hist(iphi, bins=50)
ax.flatten()[1].set_xlabel("φ")
ax.flatten()[1].set_ylabel("Counts")
labels = [r'$\pi$', r'$3\pi/4$', r'$pi/2$', r'$\pi/4$', '$0$', r'$\pi/4$', r'$\pi/2$', r'$3\pi/4$', r'$\pi$']
ax.flatten()[1].set_xlim(-np.pi, np.pi)
ax.flatten()[1].set_xticks(np.arange(-np.pi, np.pi+0.01, np.pi/4))
ax.flatten()[1].set_xticklabels(labels)

fig.suptitle("Angle Statistic for initial Velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")

plt.savefig(results + "ivel_ang" + savetemp)





fig, ax = plt.subplots(1, 4, figsize = (30, 6))
ax.flatten()[0].hist(ivx, bins=50)
ax.flatten()[0].set_xlabel("ivx")
ax.flatten()[0].set_ylabel("Counts")
ax.flatten()[1].hist(ivy, bins=50)
ax.flatten()[1].set_xlabel("ivy")
ax.flatten()[1].set_ylabel("Counts")
ax.flatten()[2].hist(ivz, bins=50)
ax.flatten()[2].set_xlabel("ivz")
ax.flatten()[2].set_ylabel("Counts")

ax.flatten()[3].hist(iv, bins=50)
ax.flatten()[3].set_xlabel("iv")
ax.flatten()[3].set_ylabel("Counts")

fig.suptitle("Statistic for initial Velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")

plt.savefig(results + "ivel_cart" + savetemp)





fig, ax = plt.subplots(1, 3, figsize = (20, 6))
xbins = np.linspace(-1.5, 1.5, 50)

ax.flatten()[0].hist2d(ivx, ivz, bins=(xbins, xbins))
ax.flatten()[0].set_xlabel("ivx")
ax.flatten()[0].set_ylabel("ivz")

ax.flatten()[1].hist2d(ivy, ivz, bins=(xbins, xbins))
ax.flatten()[1].set_xlabel("ivy")
ax.flatten()[1].set_ylabel("ivz")

ax.flatten()[2].hist2d(ivx, ivy, bins=(xbins, xbins))
ax.flatten()[2].set_xlabel("ivx")
ax.flatten()[2].set_ylabel("ivy")

fig.suptitle("Different Projection of Newton's sphere of Initial velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")

plt.savefig(results + "ivel_proj" + savetemp)





import abel
fig, ax = plt.subplots(1, 2, figsize=(20, 10))
xbins = np.linspace(-1.5, 1.5, 50)
ihist, xb, yb = np.histogram2d(ivx, ivz , bins=(xbins, xbins))
ax.flatten()[0].imshow(ihist.T, origin="lower", extent=[-1, 1, -1, 1], cmap="magma")
ax.flatten()[0].set_xlabel("← Laser Propogation ←")
ax.flatten()[0].set_ylabel("→ Polarisation →")

iimage = abel.Transform(ihist.T, method='rbasex', direction='inverse', origin="image_center")
ax.flatten()[1].imshow(iimage.transform, origin="lower", cmap="magma")
ax.flatten()[1].set_xlabel("← Laser Propogation ←")
ax.flatten()[1].set_ylabel("→ Polarisation →")

fig.suptitle("a) VMI image b) Abel inverted image (rBASEX) \n Intial Velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")
plt.savefig(results + "ivel_vmi" + savetemp)


iradial, ispeed = abel.tools.vmi.radial_intensity(kind='int2D', IM=iimage.transform)
fig, ax = plt.subplots(1, 2, figsize=(20, 6))
ax.flatten()[0].plot(iradial, ispeed)
ax.flatten()[0].set_xlabel("Radius (px)")
ax.flatten()[0].set_ylabel("Azimuthally Integrated Counts")

_,_,_,iI,ith = abel.tools.vmi.radial_integration(iimage.transform, origin=None, radial_ranges=[(14,19)])

def fun(x, A, β) :
    return A * (1 + (β / 2) * (3 * np.cos(x)**2 - 1))
    
ipopt, ipcov = curve_fit(fun, ith, iI[0])

ax.flatten()[1].scatter(ith, iI[0], label = "Radial Integrated Counts")
ax.flatten()[1].plot(ith, fun(ith, *ipopt), label = r"Fit: β = %.1f" %ipopt[1])
ax.flatten()[1].set_xlabel("θ")
labels = [r'$\pi$', r'$3\pi/4$', r'$pi/2$', r'$\pi/4$', '$0$', r'$\pi/4$', r'$\pi/2$', r'$3\pi/4$', r'$\pi$']
ax.flatten()[1].set_xlim(-np.pi, np.pi)
ax.flatten()[1].set_xticks(np.arange(-np.pi, np.pi+0.01, np.pi/4))
ax.flatten()[1].set_xticklabels(labels)
plt.legend()

fig.suptitle("PES from Abel Inverted Image and Angular distribution For Initial Velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")
plt.savefig(results + "ivel_abel_pes" + savetemp)


# Analysis on Final Velocity of electron
# It expect β to be close to 0 as PES should be more isotropic

fig, ax = plt.subplots(1, 2, figsize = (20, 6))
ax.flatten()[0].hist(theta, bins=50)
ax.flatten()[0].set_xlabel("θ")
ax.flatten()[0].set_ylabel("Counts")
labels = ['$0$', r'$\pi/4$', r'$\pi/2$', r'$3\pi/4$', r'$\pi$']
ax.flatten()[0].set_xlim(0, np.pi)
ax.flatten()[0].set_xticks(np.arange(0, np.pi+0.01, np.pi/4))
ax.flatten()[0].set_xticklabels(labels)

ax.flatten()[1].hist(phi, bins=50)
ax.flatten()[1].set_xlabel("φ")
ax.flatten()[1].set_ylabel("Counts")
labels = [r'$\pi$', r'$3\pi/4$', r'$pi/2$', r'$\pi/4$', '$0$', r'$\pi/4$', r'$\pi/2$', r'$3\pi/4$', r'$\pi$']
ax.flatten()[1].set_xlim(-np.pi, np.pi)
ax.flatten()[1].set_xticks(np.arange(-np.pi, np.pi+0.01, np.pi/4))
ax.flatten()[1].set_xticklabels(labels)

fig.suptitle("Angle Statistic for Final Velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")
plt.savefig(results + "vel_ang" + savetemp)





fig, ax = plt.subplots(1, 4, figsize = (30, 6))
ax.flatten()[0].hist(vx, bins=50)
ax.flatten()[0].set_xlabel("vx")
ax.flatten()[0].set_ylabel("Counts")
ax.flatten()[1].hist(vy, bins=50)
ax.flatten()[1].set_xlabel("vy")
ax.flatten()[1].set_ylabel("Counts")
ax.flatten()[2].hist(vz, bins=50)
ax.flatten()[2].set_xlabel("vz")
ax.flatten()[2].set_ylabel("Counts")
ax.flatten()[3].hist(v, bins=50)
ax.flatten()[3].set_xlabel("v")
ax.flatten()[3].set_ylabel("Counts")

fig.suptitle("Statistic for Final Velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")
plt.savefig(results + "vel_cart" + savetemp)





fig, ax = plt.subplots(1, 3, figsize = (20, 6))
xbins = np.linspace(-1.5, 1.5, 50)

ax.flatten()[0].hist2d(vx, vz, bins=(xbins, xbins))
ax.flatten()[0].set_xlabel("vx")
ax.flatten()[0].set_ylabel("vz")

ax.flatten()[1].hist2d(vy, vz, bins=(xbins, xbins))
ax.flatten()[1].set_xlabel("vy")
ax.flatten()[1].set_ylabel("vz")

ax.flatten()[2].hist2d(vx, vy, bins=(xbins, xbins))
ax.flatten()[2].set_xlabel("vx")
ax.flatten()[2].set_ylabel("vy")

fig.suptitle("Different Projection of Newton's sphere for Final Velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")

plt.savefig(results + "vel_proj" + savetemp)



import abel
fig, ax = plt.subplots(1, 2, figsize=(20, 10))
xbins = np.linspace(-1.5, 1.5, 50)
hist, xb, yb = np.histogram2d(vx, vz , bins=(xbins, xbins))
ax.flatten()[0].imshow(hist.T, origin="lower", extent=[-1, 1, -1, 1], cmap="magma")
ax.flatten()[0].set_xlabel("← Laser Propogation ←")
ax.flatten()[0].set_ylabel("→ Polarisation →")

image = abel.Transform(hist.T, method='rbasex', direction='inverse', origin="image_center")
ax.flatten()[1].imshow(image.transform, origin="lower", cmap="magma")
ax.flatten()[1].set_xlabel("← Laser Propogation ←")
ax.flatten()[1].set_ylabel("→ Polarisation →")

fig.suptitle("a) VMI image b) Abel inverted image (rBASEX) \n Final Velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")
plt.savefig(results + "vel_vmi" + savetemp)



radial, speed = abel.tools.vmi.radial_intensity(kind='int2D', IM=image.transform)
fig, ax = plt.subplots(1, 2, figsize=(20, 6))
ax.flatten()[0].plot(radial, speed)
ax.flatten()[0].set_xlabel("Radius (px)")
ax.flatten()[0].set_ylabel("Azimuthally Integrated Counts")

_,_,_,I,th = abel.tools.vmi.radial_integration(image.transform, origin=None, radial_ranges=[(14,19)])

def fun(x, A, β) :
    return A * (1 + (β / 2) * (3 * np.cos(x)**2 - 1))
    
popt, pcov = curve_fit(fun, th, I[0])

ax.flatten()[1].scatter(th, I[0], label = "Radial Integrated Counts")
ax.flatten()[1].plot(th, fun(th, *popt), label = r"Fit: β = %.1f" %popt[1])
ax.flatten()[1].set_xlabel("θ")
labels = [r'$\pi$', r'$3\pi/4$', r'$pi/2$', r'$\pi/4$', '$0$', r'$\pi/4$', r'$\pi/2$', r'$3\pi/4$', r'$\pi$']
ax.flatten()[1].set_xlim(-np.pi, np.pi)
ax.flatten()[1].set_xticks(np.arange(-np.pi, np.pi+0.01, np.pi/4))
ax.flatten()[1].set_xticklabels(labels)
plt.legend()

fig.suptitle("PES from Abel Inverted Image and Angular distribution For Final Velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")
plt.savefig(results + "vel_abel_pes" + savetemp)

binsize = 0.01 # eV
energy = (1.0/2) * constants.m_e * v**2 / constants.e
bins = np.arange(0, (ENE - 24.4), binsize)
fig = plt.figure(figsize=(10, 6))
plt.hist(energy, bins=bins)
plt.xlabel("Electron Energy (eV)")
plt.ylabel("Counts")
plt.title("Photo-Electron Spectra \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")
plt.savefig(results + "vel_pes" + savetemp)

