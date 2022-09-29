import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy import constants
from scipy.optimize import curve_fit


def invert(image):
    '''
    Invert Algorithm
    Replace with any invert algorithim you want
    Input: VMI Image
    Output : Inverted Image, Radial Distribution
    '''
    savetemp2 = "_%.2f" % ENE + "_%05d" % RAD + ".dat"
    np.savetxt("input" + savetemp2, image)
    image_name = "input" + savetemp2
    image_in = image
    nrow, ncol = image_in.shape
    ix = round(ncol/2)
    iz = round(nrow/2)
    command = f'./tools/F2QC.elf {image_name} -IX{ix} -IZ{iz} -M2'
    os.system(command)
    command = './tools/Meveler2.elf DefaultQ.dat'
    os.system(command)

    im1 = np.loadtxt('MEXmap.dat', delimiter=',')
    im2 = np.fliplr(im1)
    im3 = np.flipud(im2)
    im4 = np.fliplr(im3)
    mev1 = np.append(im4, im1, axis=0)
    mev2 = np.append(im3, im2, axis=0)
    mev_image = np.append(mev2, mev1, axis=1)

    with open('MEXdis.dat', 'r') as f:
        data = []
        for line in f:
            line = line.replace('D', 'E')
            data.append(line.split())
    mexdis = np.array(data, dtype=float)

    os.remove('DefaultQ.dat')
    os.remove('MEXini.dat')
    os.remove('MEXdis.dat')
    os.remove('MEXmap.dat')
    os.remove('MEXres.dat')
    os.remove('MEXsim.dat')
    os.remove(image_name)

    return mev_image, mexdis

# Get Radius and photon energy from command line


RAD = int(sys.argv[1])
ENE = float(sys.argv[2])
results = str(sys.argv[3]) + "/"
savetemp = "_%.2f" % ENE + "_%05d" % RAD + ".png"
savetempenergy = "_%.2f" % ENE + "_%05d" % RAD + ".dat"
no_of_2d_hist_bins = 101
no_of_hist_bins = 50

idata = np.loadtxt(results + "ivel_" + "%.2f" % ENE + "_%05d" % RAD + ".dat").T
data = np.loadtxt(results + "vel_" + "%.2f" % ENE + "_%05d" % RAD + ".dat").T
ipos = np.loadtxt(results + "ipos_" + "%.2f" % ENE + "_%05d" % RAD + ".dat").T

left = 0
right = 0
alpha = 0
ibeta = 0
beta = 0
recomb = 0
total = 0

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

vx = vx / np.max(v)
vy = vy / np.max(v)
vz = vz / np.max(v)
v = v / np.max(v)
phi = np.arctan2(vy, vx)
theta = np.arccos(vz / v)

ivx = ivx / np.max(iv)
ivy = ivy / np.max(iv)
ivz = ivz / np.max(iv)
iv = iv / np.max(iv)
iphi = np.arctan2(ivy, ivx)
itheta = np.arccos(ivz / iv)

x = x/np.max(r)
y = y/np.max(r)
z = z/np.max(r)
r = r / np.max(r)
pphi = np.arctan2(y, x)
ptheta = np.arccos(z / r)

# Statistic on Intial Position of electron

fig, ax = plt.subplots(1, 2, figsize=(20, 6))
ax.flatten()[0].hist(ptheta, bins=no_of_hist_bins)
ax.flatten()[0].set_xlabel("θ")
ax.flatten()[0].set_ylabel("Counts")
labels = ['$0$', r'$\pi/4$', r'$\pi/2$', r'$3\pi/4$', r'$\pi$']
ax.flatten()[0].set_xlim(0, np.pi)
ax.flatten()[0].set_xticks(np.arange(0, np.pi+0.01, np.pi/4))
ax.flatten()[0].set_xticklabels(labels)

ax.flatten()[1].hist(pphi, bins=no_of_hist_bins)
ax.flatten()[1].set_xlabel("φ")
ax.flatten()[1].set_ylabel("Counts")
labels = [r'$\pi$', r'$3\pi/4$', r'$pi/2$', r'$\pi/4$', '$0$', r'$\pi/4$',
          r'$\pi/2$', r'$3\pi/4$', r'$\pi$']
ax.flatten()[1].set_xlim(-np.pi, np.pi)
ax.flatten()[1].set_xticks(np.arange(-np.pi, np.pi+0.01, np.pi/4))
ax.flatten()[1].set_xticklabels(labels)

fig.suptitle("Angle Statistic for initial position \n Radius " + str(RAD / 10)
             + "nm Energy " + str(ENE) + "eV")
plt.savefig(results + "ipos_ang" + savetemp)


fig, ax = plt.subplots(1, 4, figsize=(30, 6))
ax.flatten()[0].hist(x/10, bins=no_of_hist_bins)
ax.flatten()[0].set_xlabel("x (nm)")
ax.flatten()[0].set_ylabel("Counts")
ax.flatten()[1].hist(y/10, bins=no_of_hist_bins)
ax.flatten()[1].set_xlabel("y (nm)")
ax.flatten()[1].set_ylabel("Counts")
ax.flatten()[2].hist(z/10, bins=no_of_hist_bins)
ax.flatten()[2].set_xlabel("z (nm)")
ax.flatten()[2].set_ylabel("Counts")
ax.flatten()[3].hist(r/10, bins=no_of_hist_bins)
ax.flatten()[3].set_xlabel("r (nm)")
ax.flatten()[3].set_ylabel("Counts")

fig.suptitle("Statistic for initial position \n Radius " + str(RAD / 10)
             + "nm Energy " + str(ENE) + "eV")

plt.savefig(results + "ipos_cart" + savetemp)


temp = int(RAD) + int(RAD) * 0.25
fig, ax = plt.subplots(1, 3, figsize=(20, 6))
xbins = np.linspace(-1.5, 1.5, no_of_2d_hist_bins)

ax.flatten()[0].hist2d(x, z, bins=(xbins, xbins))
ax.flatten()[0].set_xlabel("x")
ax.flatten()[0].set_ylabel("z")

ax.flatten()[1].hist2d(y, z, bins=(xbins, xbins))
ax.flatten()[1].set_xlabel("y")
ax.flatten()[1].set_ylabel("z")

ax.flatten()[2].hist2d(x, y, bins=(xbins, xbins))
ax.flatten()[2].set_xlabel("x")
ax.flatten()[2].set_ylabel("y")

fig.suptitle("Binned projections of intial position on different 2d surfaces \
            \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) + "eV")

plt.savefig(results + "ipos_proj" + savetemp)


# Analysis on Intial Velocity of electron
# It should has β = 2

fig, ax = plt.subplots(1, 2, figsize=(20, 6))
ax.flatten()[0].hist(itheta, bins=no_of_hist_bins)
ax.flatten()[0].set_xlabel("θ")
ax.flatten()[0].set_ylabel("Counts")
labels = ['$0$', r'$\pi/4$', r'$\pi/2$', r'$3\pi/4$', r'$\pi$']
ax.flatten()[0].set_xlim(0, np.pi)
ax.flatten()[0].set_xticks(np.arange(0, np.pi+0.01, np.pi/4))
ax.flatten()[0].set_xticklabels(labels)

xx = np.linspace(0, np.pi, no_of_hist_bins)
yy = 1.5 * len(itheta)  * (np.pi / no_of_hist_bins) * np.sin(xx) * np.cos(xx)**2
ax.flatten()[0].plot(xx, yy)

ax.flatten()[1].hist(iphi, bins=no_of_hist_bins)
ax.flatten()[1].set_xlabel("φ")
ax.flatten()[1].set_ylabel("Counts")
labels = [r'$\pi$', r'$3\pi/4$', r'$pi/2$', r'$\pi/4$', '$0$', r'$\pi/4$', r'$\pi/2$', r'$3\pi/4$', r'$\pi$']
ax.flatten()[1].set_xlim(-np.pi, np.pi)
ax.flatten()[1].set_xticks(np.arange(-np.pi, np.pi+0.01, np.pi/4))
ax.flatten()[1].set_xticklabels(labels)

fig.suptitle("Angle Statistic for initial Velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")

plt.savefig(results + "ivel_ang" + savetemp)





fig, ax = plt.subplots(1, 4, figsize = (30, 6))
ax.flatten()[0].hist(ivx, bins=no_of_hist_bins)
ax.flatten()[0].set_xlabel("ivx")
ax.flatten()[0].set_ylabel("Counts")
ax.flatten()[1].hist(ivy, bins=no_of_hist_bins)
ax.flatten()[1].set_xlabel("ivy")
ax.flatten()[1].set_ylabel("Counts")
ax.flatten()[2].hist(ivz, bins=no_of_hist_bins)
ax.flatten()[2].set_xlabel("ivz")
ax.flatten()[2].set_ylabel("Counts")

ax.flatten()[3].hist(iv, bins=no_of_hist_bins)
ax.flatten()[3].set_xlabel("iv")
ax.flatten()[3].set_ylabel("Counts")

fig.suptitle("Statistic for initial Velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")

plt.savefig(results + "ivel_cart" + savetemp)





fig, ax = plt.subplots(1, 3, figsize = (20, 6))
xbins = np.linspace(-1.5, 1.5, no_of_2d_hist_bins)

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
xbins = np.linspace(-1.5, 1.5, no_of_2d_hist_bins)
ihist, xb, yb = np.histogram2d(ivx, ivz , bins=(xbins, xbins))
ax.flatten()[0].imshow(ihist.T, origin="lower", extent=[-1, 1, -1, 1], cmap="magma")
ax.flatten()[0].set_xlabel("← Laser Propogation ←")
ax.flatten()[0].set_ylabel("→ Polarisation →")

iimg, idist = invert(ihist.T)

ax.flatten()[1].imshow(iimg, origin="lower", cmap="magma")
ax.flatten()[1].set_xlabel("← Laser Propogation ←")
ax.flatten()[1].set_ylabel("→ Polarisation →")

fig.suptitle("a) VMI image b) Abel inverted image (rBASEX) \n Intial Velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")
plt.savefig(results + "ivel_vmi" + savetemp)


iradial, ispeed = abel.tools.vmi.radial_intensity(kind='int2D', IM=iimg)
fig, ax = plt.subplots(1, 2, figsize=(20, 6))
ax.flatten()[0].plot(iradial, ispeed)
ax.flatten()[0].set_xlabel("Radius (px)")
ax.flatten()[0].set_ylabel("Azimuthally Integrated Counts")

_,_,_,iI,ith = abel.tools.vmi.radial_integration(iimg, origin=None, radial_ranges=[(31, 35)])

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

# Save initial beta
ibeta = ipopt[1]


# Analysis on Final Velocity of electron
# It expect β to be close to 0 as PES should be more isotropic

left = data[0][data[0] < 0].size
right = data[0][data[0] > 0].size
alpha = left / right
total = data[0].size
recomb = data[0][data[4] < 0].size

fvx = data[0][data[4] > 0]
fvy = data[1][data[4] > 0]
fvz = data[2][data[4] > 0]
fv = data[3][data[4] > 0]

rfv = fv.copy()

fvx = fvx / np.max(fv)
fvy = fvy / np.max(fv)
fvz = fvz / np.max(fv)
fv = fv / np.max(fv)
fphi = np.arctan2(fvy, fvx)
ftheta = np.arccos(fvz / fv)

ffvx = data[0][data[4] > 0.1]
ffvy = data[1][data[4] > 0.1]
ffvz = data[2][data[4] > 0.1]
ffv = data[3][data[4] > 0.1]

ffvx = ffvx / np.max(ffv)
ffvy = ffvy / np.max(ffv)
ffvz = ffvz / np.max(ffv)
ffv = ffv / np.max(ffv)
ffphi = np.arctan2(ffvy, ffvx)
fftheta = np.arccos(ffvz / ffv)

fig, ax = plt.subplots(1, 2, figsize = (20, 6))
ax.flatten()[0].hist(ftheta, bins=no_of_hist_bins)
ax.flatten()[0].set_xlabel("θ")
ax.flatten()[0].set_ylabel("Counts")
labels = ['$0$', r'$\pi/4$', r'$\pi/2$', r'$3\pi/4$', r'$\pi$']
ax.flatten()[0].set_xlim(0, np.pi)
ax.flatten()[0].set_xticks(np.arange(0, np.pi+0.01, np.pi/4))
ax.flatten()[0].set_xticklabels(labels)

ax.flatten()[1].hist(fphi, bins=no_of_hist_bins)
ax.flatten()[1].set_xlabel("φ")
ax.flatten()[1].set_ylabel("Counts")
labels = [r'$\pi$', r'$3\pi/4$', r'$pi/2$', r'$\pi/4$', '$0$', r'$\pi/4$', r'$\pi/2$', r'$3\pi/4$', r'$\pi$']
ax.flatten()[1].set_xlim(-np.pi, np.pi)
ax.flatten()[1].set_xticks(np.arange(-np.pi, np.pi+0.01, np.pi/4))
ax.flatten()[1].set_xticklabels(labels)

fig.suptitle("Angle Statistic for Final Velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")
plt.savefig(results + "vel_ang" + savetemp)


fig, ax = plt.subplots(1, 4, figsize = (30, 6))
ax.flatten()[0].hist(fvx, bins=no_of_hist_bins)
ax.flatten()[0].set_xlabel("vx")
ax.flatten()[0].set_ylabel("Counts")
ax.flatten()[1].hist(fvy, bins=no_of_hist_bins)
ax.flatten()[1].set_xlabel("vy")
ax.flatten()[1].set_ylabel("Counts")
ax.flatten()[2].hist(fvz, bins=no_of_hist_bins)
ax.flatten()[2].set_xlabel("vz")
ax.flatten()[2].set_ylabel("Counts")
ax.flatten()[3].hist(fv, bins=no_of_hist_bins)
ax.flatten()[3].set_xlabel("v")
ax.flatten()[3].set_ylabel("Counts")

fig.suptitle("Statistic for Final Velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")
plt.savefig(results + "vel_cart" + savetemp)


xbins = np.linspace(-1.5, 1.5, no_of_2d_hist_bins)

ax.flatten()[0].hist2d(fvx, fvz, bins=(xbins, xbins))
ax.flatten()[0].set_xlabel("vx")
ax.flatten()[0].set_ylabel("vz")

ax.flatten()[1].hist2d(fvy, fvz, bins=(xbins, xbins))
ax.flatten()[1].set_xlabel("vy")
ax.flatten()[1].set_ylabel("vz")

ax.flatten()[2].hist2d(fvx, fvy, bins=(xbins, xbins))
ax.flatten()[2].set_xlabel("vx")
ax.flatten()[2].set_ylabel("vy")

fig.suptitle("Different Projection of Newton's sphere for Final Velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")

plt.savefig(results + "vel_proj" + savetemp)



import abel
fig, ax = plt.subplots(1, 2, figsize=(20, 10))
xbins = np.linspace(-1.5, 1.5, no_of_2d_hist_bins)
hist, xb, yb = np.histogram2d(fvx, fvz , bins=(xbins, xbins))
ax.flatten()[0].imshow(hist.T, origin="lower", extent=[-1, 1, -1, 1], cmap="magma")
ax.flatten()[0].set_xlabel("← Laser Propogation ←")
ax.flatten()[0].set_ylabel("→ Polarisation →")

img, dist = invert(hist.T)

ax.flatten()[1].imshow(img, origin="lower", cmap="magma")
ax.flatten()[1].set_xlabel("← Laser Propogation ←")
ax.flatten()[1].set_ylabel("→ Polarisation →")

fig.suptitle("a) VMI image b) Abel inverted image (Meveler) \n Final Velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")
plt.savefig(results + "vel_vmi" + savetemp)



radial, speed = abel.tools.vmi.radial_intensity(kind='int2D', IM=img)
fig, ax = plt.subplots(1, 2, figsize=(20, 6))
ax.flatten()[0].plot(radial, speed)
ax.flatten()[0].set_xlabel("Radius (px)")
ax.flatten()[0].set_ylabel("Azimuthally Integrated Counts")

_,_,_,I,th = abel.tools.vmi.radial_integration(img, origin=None, radial_ranges=[(31, 35)])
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

# Save initial beta
beta = popt[1]


fig, ax = plt.subplots(1, 2, figsize=(20, 10))
xbins = np.linspace(-1.5, 1.5, no_of_2d_hist_bins)
fhist, fxb, fyb = np.histogram2d(ffvx, ffvz , bins=(xbins, xbins))
ax.flatten()[0].imshow(fhist.T, origin="lower", extent=[-1, 1, -1, 1], cmap="magma")
ax.flatten()[0].set_xlabel("← Laser Propogation ←")
ax.flatten()[0].set_ylabel("→ Polarisation →")

fimg, fdist = invert(fhist.T)

ax.flatten()[1].imshow(fimg, origin="lower", cmap="magma")
ax.flatten()[1].set_xlabel("← Laser Propogation ←")
ax.flatten()[1].set_ylabel("→ Polarisation →")

fig.suptitle("a) VMI image b) Abel inverted image (Meveler)\n After removing electron below 0.1 eV \n Final Velocities \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")
plt.savefig(results + "vel_vmi_rm" + savetemp)



fradial, fspeed = abel.tools.vmi.radial_intensity(kind='int2D', IM=fimg)
fig, ax = plt.subplots(1, 2, figsize=(20, 6))
ax.flatten()[0].plot(fradial, fspeed)
ax.flatten()[0].set_xlabel("Radius (px)")
ax.flatten()[0].set_ylabel("Azimuthally Integrated Counts")

_,_,_,fI,fth = abel.tools.vmi.radial_integration(fimg, origin=None, radial_ranges=[(31, 35)])
def fun(x, A, β) :
    return A * (1 + (β / 2) * (3 * np.cos(x)**2 - 1))

fpopt, fpcov = curve_fit(fun, fth, fI[0])

ax.flatten()[1].scatter(fth, fI[0], label = "Radial Integrated Counts")
ax.flatten()[1].plot(fth, fun(fth, *fpopt), label = r"Fit: β = %.1f" %fpopt[1])
ax.flatten()[1].set_xlabel("θ")
labels = [r'$\pi$', r'$3\pi/4$', r'$pi/2$', r'$\pi/4$', '$0$', r'$\pi/4$', r'$\pi/2$', r'$3\pi/4$', r'$\pi$']
ax.flatten()[1].set_xlim(-np.pi, np.pi)
ax.flatten()[1].set_xticks(np.arange(-np.pi, np.pi+0.01, np.pi/4))
ax.flatten()[1].set_xticklabels(labels)
plt.legend()

fig.suptitle("PES from Abel Inverted Image and Angular distribution For Final Velocities \n After removing electron below 0.1 eV \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")
plt.savefig(results + "vel_abel_pes_rm" + savetemp)

# Save initial beta
fbeta = fpopt[1]

binsize = 0.01 # eV
energy = (1.0/2) * constants.m_e * rfv**2 / constants.e
bins = np.arange(0, (ENE - 24.4) + 1, binsize)
hist, es = np.histogram(energy, bins=bins)
np.savetxt(results + "ebins" + savetempenergy, np.c_[es[:-1], hist, hist / np.amax(hist)])
fig = plt.figure(figsize=(10, 6))
plt.hist(energy, bins=bins)
plt.xlabel("Electron Energy (eV)")
plt.ylabel("Counts")
plt.title("Photo-Electron Spectra \n Radius " + str(RAD / 10) + "nm Energy " + str(ENE) +  "eV")
plt.savefig(results + "vel_pes" + savetemp)
print(str(ENE) + "\t" + str(RAD / 10) + "\t" + str(total) +"\t"
        + str(recomb) + "\t" + str(1.0 * recomb / total) + "\t"
        + str(left) + "\t" + str(right) + "\t"
        + str(alpha) + "\t" + str(round(ibeta, 2)) + "\t" + str(round(fbeta, 2)) + "\t" + str(round(beta, 2)))
