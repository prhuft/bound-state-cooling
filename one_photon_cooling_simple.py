"""
Sub-doppler cooling with spin. Representative level schemes for polarization 
gradient and gray molasses cooling, which both use a single cooling field.

See https://arxiv.org/pdf/2406.19153 section B Spin cooling theory.

Reproduces plots from figure 6. 
"""

from matplotlib... # todo

from qutip import Qobj
from qutip.core.operators import create, destroy
from qutip.solver.steadystate import steadystate

from sympy.physics.wigner import wigner_3j, wigner_6j, clebsch_gordan
# from h5py ... # todo install

n_max = 8 # harmonic states
eta = 0.05 # Lamb-Dicke parameter
nu = 10 # trap frequency-- not specified in Fig 6 caption, but maybe in text?
gamma = 1000 # upper state decay rate


# TODO could be dataclass. 
cooling_schemes = {
    "pg": {
        "j_g": 1,
        "j_e": 2,
        "delta": -20, # units gamma
        "gamma_over_delta_sq": np.linspace(1, 100, 10) # x range for 2D plot
        "delta_over_gamma": np.linspace(1, 100, 10) # y range for 2D plot
    },
    "gm": {
        "j_g": 1,
        "j_e": 1,
        "delta": 20, # units gamma
        "gamma_over_delta_sq": np.linspace(1, 20, 10) # x range for 2D plot
        "delta_over_gamma": np.linspace(1, 100, 10) # y range for 2D plot
    } 
}

def c0(f_g, f_e):
    return (
        (-1)**(3*f_g - f_e + 1) * np.sqrt(1/3) * (2*f_e + 1) / np.sqrt(2 * f_g + 1) 
        * wigner_3j(f_g, 1, f_e, 1, f_g, 0) * abs(wigner_6j(1, f_g, f_e, 0, 1/2, f_g))**2
    )

def c1(f_g, f_e):
    return (
        (-1) ** (3 * f_g - f_e) * np.sqrt(3/2) * (2 * f_e + 1) / np.sqrt(f_g * (f_g + 1) * (2 * f_g + 1)) \
        * wigner_3j(f_g, 1, f_e 1, f_g, 1) * abs(wigner_6j(1, f_g, f_e, 0, 1/2, f_g))**2
    )

def c2(f_g, f_e):
    return (
        (-1) ** (3 * f_g - f_e) * np.sqrt(30/(f_g*(f_g + 1)*(2*f_g+1)*(2*f_g-1)*(2*f_g+3))) \
        (2*f_e + 1) * wigner_3j(f_g, 1, f_e 1, f_g, 2) * abs(wigner_6j(1, f_g, f_e, 0, 1/2, f_g))**2
    )

def oscillator_strength(j_g, j_e, i, f_g, f_e):
    return (
        (-1) ** (f_g + j_g + i + 1) * np.sqrt((2 * f_e + 1) * (2 * j_g + 1)) \
        * wigner_6j(j_e, j_g, 1, f_g, f_e, i)
    )

def dipole_operator(q, j_g, j_e, f_g, f_e, i=0):
    
    dim = 2 * f_g + 1 + 2 * f_e + 1

    d_q = np.zeros((dim, dim), dtype=complex)

    big_o = oscillator_strength(j_g, j_e, i, f_g, f_e)

    for i,m_g in enumerate(np.arange(-f_g, f_g + 1, 1)):
        for j,m_e in enumerate(np.arange(-f_e, f_e + 1, 1)):
            d_q[i, 2 * f_g + 1 + j] = big_o * clebsch_gordon(f_g, 1, f_e, m_g, q, m_e)

    return Qobj(d_q) # TODO wrap as operator

def dipole_x_operator(j_g, j_e, f_g, f_e, i=0)
    return (dipole_operator(1, j_g, j_e, f_g, f_e) + dipole_operator(-1, j_g, j_e, f_g, f_e)) / np.sqrt(2)

def dipole_z_operator(j_g, j_e, f_g, f_e, i=0):
    return dipole_operator(0, j_g, j_e, f_g, f_e)

def collapse_operator(omega, delta, gamma, q, j_g, j_e, f_g, f_e, i=0): -> 
    ... # eq 64 in paper

    d_q = dipole_operator(q, j_g, j_e, f_g, f_e, i)
    d_x = dipole_x_operator(j_g, j_e, f_g, f_e, i)
    kx = eta * (create(dim) + destroy(dim))

    l_eff = np.sqrt(gamma) * omega / 2 / (delta - 1j / 2) * (d_q * (dag(d_z) + 1j*kx (dag(dz) + dag(dx))))
    return l_eff

    # don't need to do this:
    # dim = 2 * f_g + 1 + 2 * f_e + 1

    # l_eff = np.zeros((dim, dim), dtype=complex)

    # for i,m_g in enumerate(np.arange(-f_g, f_g + 1, 1)):
    #     for j,m_e in enumerate(np.arange(-f_e, f_e + 1, 1)):
    #         l_eff[2 * f_g + 1 + j, i] = (
    #             np.sqrt(gamma) * omega / 2 / (delta - 1j / 2) * (d)
    #         )

def h_eff_sigma_sigma(omega, delta, gamma, f_g, f_e): -> 
    ... # eq 63 in paper for the sigma+ - sigma- field configuration
    # nu a_dagger * a + omega**2/delta (C^(0) + C^(2)(F_z**2 = F**2/3)) \
    # + k x omega**2/delta * C^(2)(F_x * F_z + F_z * F_x)
    # i think k x gets replaced with eta * (a + a_dagger), but double check

    # how are the f's defined? 

if __name__ == 'main':

    results = []

    for scheme in cooling_schemes:
        ...

        n_grid = np.zeros(...) # shape from grid params
        for i,delta in ... # units gamma:
            for j,gamma in ... # units gamma:
                # build Hamiltonian
                # solve steadystate for mean occupation number, store
                n_grid[i,j] = 

        results.append(n_grid)

    for res in results:
        ...
        # save results to an h5 file in case we want to regenerate the plots
        # save an imshow plot to ./outputs/__root_of_this_script__/descriptive_plot_name.png
