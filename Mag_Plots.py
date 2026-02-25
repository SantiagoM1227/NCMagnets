import numpy as np 
import matplotlib.pyplot as plt
import pandas as pd 

s = 55.43  # sagitta mm
gfr = 30 # good field region (mm)

#file = "~/.wine/drive_c/femm42/B_x_mag.txt"
file = "./B_x_t.txt"
#file = "./B_x_t_extended_sagitta.xt.txt"
data = pd.read_csv(file, delim_whitespace=True, header=None, names=['x', 'B_x'])
print(data)
mask  = data['x'] < 60  # Adjust the threshold as needed

delta_B_B0 = np.log10(np.abs(data['B_x'] -data['B_x'][0]) / data['B_x'][0])

def plot_B_or_deltaB(data, mask, B_or_deltaB='B'):
    if B_or_deltaB == 'B':
        plt.plot(data['x'][mask], data['B_x'][mask], label='B_x')
        plt.ylabel(r'$\log_{10}(\Delta B / B_0)$')
        plt.title('Magnetic Field B and Normalized B / B_0')
    elif B_or_deltaB == 'deltaB':
        plt.plot(data['x'][mask], delta_B_B0[mask], label=r'$\Delta B / B_0$')
        #add verticlal line at x = gfr and mark the value of delta_B_B0 at that point
        plt.title(r'Magnetic Field $B_y$ vs $x$')
        plt.ylabel(r'$B_y(x)$ [T]') 
    plt.axvline(x=gfr, color='r', linestyle='--', label='Good Field Region')
    plt.text(gfr, delta_B_B0[mask][np.argmin(np.abs(data['x'][mask] - gfr))], f'{delta_B_B0[mask][np.argmin(np.abs(data["x"][mask] - gfr))]:.2f}', color='r', ha='right')
   


    plt.xlabel('x (mm)')

    plt.legend()
    plt.grid()
    plt.show()
def plot_H_vs_B_curve(file):
    data = pd.read_csv(file, delim_whitespace=True, header=None, names=['B', 'H'])
    plt.plot(data['H'], data['B'], label='H vs B')
    #add horiztal line at B = 1.45 T and mark the value of  at that point
    plt.axhline(y=1.45, color='r', linestyle='--', label='B = 1.45 T')
    plt.xlabel('H (A/m)')
    plt.ylabel('B (T)')
    plt.title('H vs B Curve')
    plt.legend()
    plt.grid()
    plt.show()

plot_H_vs_B_curve("./M1200-100A(45).dat")
