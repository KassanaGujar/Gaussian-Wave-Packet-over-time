import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation

x0 = 0.0
sigma = 1.0
k0 = 2
x = np.linspace(-10, 10, 1000)
i = 1j
steps = 1000

dx = x[1] - x[0]        # spacing between x points
N = len(x)              # number of points
k = 2*np.pi * np.fft.fftfreq(N, d=dx)
dt = 0.01               # time step

V_x = np.zeros_like(x)
barrier_width = 1.0
barrier_height = 2
V_x[(x>2) & (x<3)] = barrier_height

print("First 10 k values:", k[:10])


gaussian_part = np.exp(-(x - x0)**2 / (2 * sigma**2))

momentum_part = np.exp(1j * k0 * x)


Psi = gaussian_part * momentum_part

norm = np.trapz(np.abs(Psi)**2, x)

Psi = Psi / np.sqrt(norm)

Psi_new = Psi.copy()
for i in range(steps):

# Fourier transform to momentum space
    Psi_k = np.fft.fft(Psi_new)

# Multiply by kinetic phase factor (time evolution in momentum space)
    Psi_k *= np.exp(-1j * k**2 * dt / 2)

# Inverse Fourier transform: back to position space
    Psi_new = np.fft.ifft(Psi_k)

# Normalize the wave function
    norm = np.trapz(np.abs(Psi_new)**2, x)
    print(f"Step {i}: Norm = {norm}")


fx, ax = plt.subplots()
line_real, = ax.plot([],[], label='Real part', color='blue')
line_imag, = ax.plot([],[], label = 'imaginary part', color = "red")
line_prob, = ax.plot([], [], color="black", linewidth=2, label="|Psi|^2")

def boundarys():
    ax.set_xlim(-10,10)
    ax.set_ylim(-1,1)
    return line_real, line_imag,  line_prob

def update(frame):
    global Psi_new
    # Evolve Psi by one timestep
    Psi_new = Psi_new * np.exp(-1j * V_x * dt/2)

    Psi_k = np.fft.fft(Psi_new); Psi_k *= np.exp(-1j * k**2 * dt / 2); Psi_new = np.fft.ifft(Psi_k)

    Psi_new = Psi_new * np.exp(-1j * V_x * dt / 2 )
    
    line_real.set_data(x, np.real(Psi_new))
    line_imag.set_data(x, np.imag(Psi_new))
    line_prob.set_data(x, np.abs(Psi_new)**2)
    return line_real, line_imag, line_prob
    
ax.plot(x, V_x, label='Potential V(x)', color='green', linestyle=':')
ani = matplotlib.animation.FuncAnimation(fx, update, frames=200, init_func= boundarys, blit=True)

#plt.figure(figsize=(10, 6))
#plt.plot(x, np.real(Psi_new), label='Real part', color='blue', linestyle='-')
#plt.plot(x, np.imag(Psi_new), label='Imaginary part', color='red', linestyle='--')
#plt.plot(x, np.abs(Psi_new)**2, label='Probability density ($|\Psi|^2$)', color='black', linewidth=2)
#plt.title("Gaussian Wave Packet with Momentum")
#plt.xlabel("Position (x)")
#plt.legend()
#plt.grid(True)
plt.show()