# Nuclear Observables Calculator Version 6
# Derived from Glasstone and Dolan (1977), EM-1, and LANL (Eilers, 1999)
# Modernized & Optimized with Plotting Support and Command Line Interface
# C.J. Miko (CAO Feb 2025) & Assistant (Feb 2025)

import math
import os
import argparse
import matplotlib.pyplot as plt
import numpy as np

# Global Constants
PI = math.pi
E = math.e
STEFAN_BOLTZMANN = 5.670374e-8    # W/(m^2*K^4)
KT_TO_J = 2.39006e-13             # kt/J
KT_SEC_TO_W = 4.184e12            # kt/sec to W
RHO_0 = 1.225e-3                  # gm/cm^3 (sea level air density)
RHO_0_GL = 1.29                   # gm/l
H_KM = 8.0                        # Scale height of atmosphere (km)
KM_TO_FT_FACTOR = 3280.8399       # feet per km
FT_TO_M_FACTOR = 0.3048           # meters per foot
H_FT = KM_TO_FT_FACTOR * H_KM     # Scale height of atmosphere (ft)
K_CONST = 1.189e-8                # constant for phi5 logic

# Thermal partition lookup table (Glasstone & Dolan, Table 7.88)
F_LIST = [
    0.35, 0.36, 0.39, 0.41, 0.43,  # 20k ft (Row 0)
    0.35, 0.36, 0.39, 0.41, 0.43,  # 30k ft (Row 1)
    0.35, 0.36, 0.38, 0.40, 0.42,  # 40k ft
    0.35, 0.36, 0.38, 0.40, 0.42,  # 50k ft
    0.35, 0.37, 0.38, 0.40, 0.42,  # 60k ft
    0.36, 0.37, 0.39, 0.40, 0.42,  # 70k ft
    0.37, 0.38, 0.39, 0.41, 0.43,  # 80k ft
    0.38, 0.39, 0.40, 0.41, 0.43,  # 90k ft
    0.40, 0.40, 0.41, 0.42, 0.45   # 100k ft
]

def km_to_ft(alt_km):
    # Converts altitude from kilometers to feet.
    return KM_TO_FT_FACTOR * alt_km

def calculate_shob(yield_kt, hob_m):
    # Calculates Scaled Height of Burst and determines the regime.
    shob = hob_m / (yield_kt ** (1.0 / 3.0))
    
    if 0.0 <= shob < 5.0:
        regime = 1
        description = 'Regime 1 - Tmin will be delayed and T2max will be degraded'
    elif 5.0 <= shob < 22.0:
        regime = 2
        description = 'Regime 2 - Tmin will be delayed and T2max will be degraded'
    elif 22.0 <= shob < 54.0:
        regime = 3
        description = 'Regime 3 - late-time T2max effects'
    elif 54.0 <= shob < 122.0:
        regime = 4
        description = 'Regime 4 - late-time fireball will be perturbed from spherical shape'
    else:
        regime = 5
        description = 'Free air regime - ground reflections do not perturb fireball before buoyant forces act'
        
    return shob, regime, description

def radius_tmin(yield_kt):
    # Calculates fireball radius at thermal minimum.
    return (90.0 * FT_TO_M_FACTOR) * (yield_kt ** (2.0 / 5.0))

def time_tmin(yield_kt, r_tmin, shob, alt_ft):
    # Calculates time of thermal minimum using the phi5 method.
    rho_gl = RHO_0_GL * (E ** (-alt_ft / H_FT))
    
    tmin_fa = ((rho_gl * K_CONST * (2.0 * r_tmin) ** 5.0) / yield_kt) ** 0.5
    tmin_sfc = ((rho_gl * K_CONST * (2.0 * r_tmin) ** 5.0) / (0.5 * yield_kt)) ** 0.5
    
    # Linear interpolation between free-air and surface limits
    shob_fa = 22.0
    if shob < shob_fa:
        qa = shob / shob_fa
    else:
        qa = 1.0
    qam = 1.0 - qa
    
    tmin = (qa * tmin_fa) + (qam * tmin_sfc)
    return tmin_fa, tmin_sfc, tmin

def power_tmin(r_tmin, temp_min):
    # Calculates power output at thermal minimum.
    pmin = KT_TO_J * 4.0 * PI * STEFAN_BOLTZMANN * (temp_min ** 4.0) * (r_tmin ** 2.0)
    pmin_w = KT_SEC_TO_W * pmin
    return pmin, pmin_w

def radius_breakaway(yield_kt, shob):
    # Calculates fireball radius at breakaway.
    r_break_fa = (110.0 * FT_TO_M_FACTOR) * (yield_kt ** (2.0 / 5.0))
    r_break_sfc = (145.0 * FT_TO_M_FACTOR) * (yield_kt ** (2.0 / 5.0))
    
    shob_fa = 22.0
    if shob < shob_fa:
        qa = shob / shob_fa
    else:
        qa = 1.0
    qam = 1.0 - qa
    
    r_break = (qa * r_break_fa) + (qam * r_break_sfc)
    return r_break_fa, r_break_sfc, r_break

def time_breakaway(yield_kt, r_break, r_break_fa, r_break_sfc, alt_ft):
    # Calculates time of breakaway using the phi5 method.
    rho_gl = RHO_0_GL * (E ** (-alt_ft / H_FT))
    
    t_break_fa = ((rho_gl * K_CONST * (2.0 * r_break_fa) ** 5.0) / yield_kt) ** 0.5
    t_break_sfc = ((rho_gl * K_CONST * (2.0 * r_break_sfc) ** 5.0) / yield_kt) ** 0.5
    t_break = ((rho_gl * K_CONST * (2.0 * r_break) ** 5.0) / yield_kt) ** 0.5
    
    return t_break_fa, t_break_sfc, t_break

def power_breakaway(r_break, r_break_fa, r_break_sfc, temp_min):
    # Calculates power output at breakaway.
    p_break_fa = KT_TO_J * 4.0 * PI * STEFAN_BOLTZMANN * (temp_min ** 4.0) * (r_break_fa ** 2.0)
    p_break_sfc = KT_TO_J * 4.0 * PI * STEFAN_BOLTZMANN * (temp_min ** 4.0) * (r_break_sfc ** 2.0)
    p_break = KT_TO_J * 4.0 * PI * STEFAN_BOLTZMANN * (temp_min ** 4.0) * (r_break ** 2.0)
    
    return p_break, KT_SEC_TO_W * p_break, p_break_fa * KT_SEC_TO_W, p_break_sfc * KT_SEC_TO_W

def density_ratio_calc(alt_ft):
    # Calculates atmospheric density ratio and scale heights.
    rho = RHO_0 * (E ** (-alt_ft / H_FT))
    rhorat = rho / RHO_0
    n_scaleheights = alt_ft / H_FT
    return rhorat, n_scaleheights

def power_t2max(yield_kt, rhorat, shob):
    # Calculates power output at second maximum.
    p2max_fa = (3.56 * (yield_kt ** 0.59)) / (rhorat ** 0.45)
    p2max_sfc = (3.56 * ((yield_kt / 2.0) ** 0.59)) / (rhorat ** 0.45)
    
    shob_fa = 54.0
    if shob < shob_fa:
        qa = shob / shob_fa
    else:
        qa = 1.0
    qam = 1.0 - qa
    
    p2max = (qa * p2max_fa) + (qam * p2max_sfc)
    return p2max, p2max * KT_SEC_TO_W, p2max_fa * KT_SEC_TO_W, p2max_sfc * KT_SEC_TO_W

def time_t2max(yield_kt, rhorat, shob):
    # Calculates time of second maximum.
    t2max_fa = (0.038 * (yield_kt ** 0.44)) * (rhorat ** 0.36)
    t2max_sfc = (0.038 * ((yield_kt / 2.0) ** 0.44)) * (rhorat ** 0.36)
    
    shob_fa = 122.0
    if shob < shob_fa:
        qa = shob / shob_fa
    else:
        qa = 1.0
    qam = 1.0 - qa
    
    t2max = (qa * t2max_fa) + (qam * t2max_sfc)
    return t2max, t2max_fa, t2max_sfc

def shock_radius_t2(yield_kt, t2max_sec, alt_ft):
    # Calculates estimated shock wave radius at T2max using phi5 method.
    rho_gl = RHO_0_GL * (E ** (-alt_ft / H_FT))
    t2_ms = t2max_sec * 1000.0
    r_shock = ((yield_kt * (t2_ms ** 2.0)) / (32.0 * rho_gl * K_CONST)) ** 0.2
    return r_shock

def double_interpolate_partition(alt_ft, yield_kt):
    # Performs bilinear interpolation for thermal partition based on altitude and yield.
    if alt_ft < 20000.0:
        return 0.35
        
    # Table indices
    index_a = 5 * int((alt_ft - 20000.0) / 10000.0)
    index_b = 5 + index_a
    
    # Altitude linear interpolation factor
    qa = (alt_ft % 10000.0) / 10000.0
    qam = 1.0 - qa
    
    # Yield log10 interpolation
    logy = math.log10(yield_kt)
    qy = logy % 1.0
    qym = 1.0 - qy
    
    # Update indices for yield column
    idx_a = int(index_a + (logy - qy))
    idx_b = int(5 + idx_a)
    idx_c = idx_a + 1
    idx_d = idx_b + 1
    
    # Interpolation steps
    falt1 = (qam * F_LIST[idx_a]) + (qa * F_LIST[idx_b])
    falt2 = (qam * F_LIST[idx_c]) + (qa * F_LIST[idx_d])
    
    return (qym * falt1) + (qy * falt2)

def generate_partition_grid_plot(yield_kt, alt_ft):
    # Visualizes the energy partitioning table and where the test case falls on the grid
    f_grid = np.array([
        [0.35, 0.36, 0.39, 0.41, 0.43],  # 20k ft
        [0.35, 0.36, 0.39, 0.41, 0.43],  # 30k ft
        [0.35, 0.36, 0.38, 0.40, 0.42],  # 40k ft
        [0.35, 0.36, 0.38, 0.40, 0.42],  # 50k ft
        [0.35, 0.37, 0.38, 0.40, 0.42],  # 60k ft
        [0.36, 0.37, 0.39, 0.40, 0.42],  # 70k ft
        [0.37, 0.38, 0.39, 0.41, 0.43],  # 80k ft
        [0.38, 0.39, 0.40, 0.41, 0.43],  # 90k ft
        [0.40, 0.40, 0.41, 0.42, 0.45]   # 100k ft
    ])
    
    alts = [20, 30, 40, 50, 60, 70, 80, 90, 100]  # k ft
    yields = [1, 10, 100, 1000, 10000]            # kt
    
    fig, ax = plt.subplots(figsize=(8, 6))
    im = ax.imshow(f_grid, cmap='YlOrRd', origin='lower', aspect='auto')
    
    # Add values inside cells
    for i in range(len(alts)):
        for j in range(len(yields)):
            ax.text(j, i, f'{f_grid[i, j]:.2f}', ha='center', va='center', color='black', fontweight='bold')
            
    # Configure axes
    ax.set_xticks(range(len(yields)))
    ax.set_xticklabels([f'{y}' for y in yields])
    ax.set_yticks(range(len(alts)))
    ax.set_yticklabels([f'{a}k' for a in alts])
    
    ax.set_xlabel('Yield (kt)', fontsize=12)
    ax.set_ylabel('Altitude (ft)', fontsize=12)
    ax.set_title('Glasstone & Dolan Thermal Partition Grid (Table 7.88)', fontsize=13, fontweight='bold')
    
    # Calculate mapping coordinates for our current scenario
    try:
        x_pos = math.log10(yield_kt)
    except ValueError:
        x_pos = 0.0
        
    y_pos = (alt_ft - 20000.0) / 10000.0
    
    ax.plot(x_pos, y_pos, '*', color='blue', markersize=15, label=f'Current Scenario ({yield_kt} kt, {alt_ft/1000.0:.1f}k ft)')
    ax.legend(loc='upper left')
    
    plt.colorbar(im, label='Thermal Partition Value (f)')
    plt.tight_layout()
    plt.savefig('nuke_partition_grid.png', dpi=150)
    plt.show()

def generate_hob_regimes_plot(yield_kt, hob_m):
    # Visualizes Height of Burst threshold regimes and shaded SHOB regimes
    yield_array = np.logspace(0, 4, 300)
    
    # SHOB boundaries in HOB (m)
    hob_0 = np.zeros_like(yield_array)
    hob_5 = 5.0 * (yield_array ** (1./3.))
    hob_22 = 22.0 * (yield_array ** (1./3.))
    hob_54 = 54.0 * (yield_array ** (1./3.))
    hob_122 = 122.0 * (yield_array ** (1./3.))
    hob_max = 10000 * np.ones_like(yield_array)
    
    fig, ax = plt.subplots(figsize=(10, 7))
    
    # Shaded SHOB Regimes
    ax.fill_between(yield_array, hob_0, hob_5, color='gray', alpha=0.15, label='Regime 1 (SHOB < 5)')
    ax.fill_between(yield_array, hob_5, hob_22, color='brown', alpha=0.15, label='Regime 2 (5 <= SHOB < 22)')
    ax.fill_between(yield_array, hob_22, hob_54, color='orange', alpha=0.15, label='Regime 3 (22 <= SHOB < 54)')
    ax.fill_between(yield_array, hob_54, hob_122, color='yellow', alpha=0.15, label='Regime 4 (54 <= SHOB < 122)')
    ax.fill_between(yield_array, hob_122, hob_max, color='lightblue', alpha=0.15, label='Regime 5 (SHOB >= 122)')
    
    # Threshold curves
    h_fallout = (180. * FT_TO_M_FACTOR) * (yield_array ** 0.4)
    h_sfc = (350. * FT_TO_M_FACTOR) * (yield_array ** (1./3.))
    h_mls = (800. * FT_TO_M_FACTOR) * (yield_array ** (1./3.))
    
    ax.plot(yield_array, h_fallout, '-', color='green', linewidth=2, label='Local Fallout Threshold (H_fallout)')
    ax.plot(yield_array, h_sfc, '--', color='purple', linewidth=2, label='Fireball Surface Contact (H_sfc)')
    ax.plot(yield_array, h_mls, ':', color='red', linewidth=2, label='Mass Loading Stem (H_mls)')
    
    # Regime Shading Labels
    ax.text(1.5, 2.5, 'Regime 1', fontsize=9, style='italic', weight='bold')
    ax.text(1.5, 10, 'Regime 2', fontsize=9, style='italic', weight='bold')
    ax.text(1.5, 35, 'Regime 3', fontsize=9, style='italic', weight='bold')
    ax.text(1.5, 80, 'Regime 4', fontsize=9, style='italic', weight='bold')
    ax.text(1.5, 200, 'Regime 5', fontsize=9, style='italic', weight='bold')
    
    # Plot current scenario
    ax.plot(yield_kt, hob_m, 'X', color='blue', markersize=12, label=f'Current Scenario ({yield_kt} kt, {hob_m} m HOB)')
    
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlim(1.0, 10000.0)
    ax.set_ylim(1.0, 5000.0)
    ax.set_xlabel('Yield (kt)', fontsize=11)
    ax.set_ylabel('Height of Burst (m)', fontsize=11)
    ax.set_title('Height of Burst (HOB) Thresholds & Shaded SHOB Regimes', fontsize=12, fontweight='bold')
    ax.grid(True, which='both', ls='--')
    ax.legend(loc='upper left', ncol=2, fontsize=8)
    plt.tight_layout()
    plt.savefig('nuke_hob_regimes.png', dpi=150)
    plt.show()

def generate_plots(yield_kt, hob_m, t_min_ms, r_tmin, pmin_w, t_break_ms, r_break, pbreak_w, t2_ms, r_shock, p2max_w, t_cloud):
    # Generates beautiful visualizations of fireball characteristics, power output, and cloud expansion.
    times = [t_min_ms, t_break_ms, t2_ms]
    radii = [r_tmin, r_break, r_shock]
    powers = [pmin_w, pbreak_w, p2max_w]
    
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))
    
    # Plot 1: Fireball & Shock Radius Evolution
    axes[0].plot(times, radii, 'o--', color='crimson', markersize=8, label='Fireball/Shock Wave')
    
    # Correcting visual annotations (using native line breaks inside raw f-string to prevent artifact bugs)
    axes[0].annotate(f'Thermal Min\n({t_min_ms:.1f} ms, {r_tmin:.1f} m)', (t_min_ms, r_tmin),
                     textcoords='offset points', xytext=(15, -15), ha='center', fontsize=9,
                     arrowprops=dict(arrowstyle='->', color='gray'))
    axes[0].annotate(f'Breakaway\n({t_break_ms:.1f} ms, {r_break:.1f} m)', (t_break_ms, r_break),
                     textcoords='offset points', xytext=(15, -15), ha='center', fontsize=9,
                     arrowprops=dict(arrowstyle='->', color='gray'))
    axes[0].annotate(f'Shock @ T2max\n({t2_ms:.1f} ms, {r_shock:.1f} m)', (t2_ms, r_shock),
                     textcoords='offset points', xytext=(-60, 15), ha='center', fontsize=9,
                     arrowprops=dict(arrowstyle='->', color='gray'))
                     
    axes[0].set_xscale('log')
    axes[0].set_yscale('log')
    axes[0].set_xlabel('Time (ms)', fontsize=11)
    axes[0].set_ylabel('Radius (m)', fontsize=11)
    axes[0].set_title('Fireball & Shock Radius Evolution', fontsize=12, fontweight='bold')
    axes[0].grid(True, which='both', ls='--')
    axes[0].legend()
    
    # Plot 2: Thermal Power Output over Time
    axes[1].plot(times, powers, 'o--', color='orange', markersize=8, label='Power Output')
    
    axes[1].annotate(f'P_min\n({t_min_ms:.1f} ms, {pmin_w:.2e} W)', (t_min_ms, pmin_w),
                     textcoords='offset points', xytext=(20, -15), ha='center', fontsize=9,
                     arrowprops=dict(arrowstyle='->', color='gray'))
    axes[1].annotate(f'P_break\n({t_break_ms:.1f} ms, {pbreak_w:.2e} W)', (t_break_ms, pbreak_w),
                     textcoords='offset points', xytext=(20, -15), ha='center', fontsize=9,
                     arrowprops=dict(arrowstyle='->', color='gray'))
    axes[1].annotate(f'P_2max\n({t2_ms:.1f} ms, {p2max_w:.2e} W)', (t2_ms, p2max_w),
                     textcoords='offset points', xytext=(-40, 10), ha='center', fontsize=9,
                     arrowprops=dict(arrowstyle='->', color='gray'))
                     
    axes[1].set_xscale('log')
    axes[1].set_yscale('log')
    axes[1].set_xlabel('Time (ms)', fontsize=11)
    axes[1].set_ylabel('Power (W)', fontsize=11)
    axes[1].set_title('Thermal Power Output over Time', fontsize=12, fontweight='bold')
    axes[1].grid(True, which='both', ls='--')
    axes[1].legend()
    
    # Plot 3: Cloud Diameter over Time
    cloud_times = list(range(int(t_cloud), 11))
    cloud_diameters = [0.65 * (t ** (3./7.)) * (yield_kt ** (2. * math.log10(t) / 7.)) for t in cloud_times]
    
    axes[2].plot(cloud_times, cloud_diameters, 's-', color='teal', linewidth=2, label='Cloud Diameter')
    axes[2].set_xlabel('Time (min)', fontsize=11)
    axes[2].set_ylabel('Diameter (km)', fontsize=11)
    axes[2].set_title('Mushroom Cloud Expansion over Time', fontsize=12, fontweight='bold')
    axes[2].grid(True, which='both', ls='--')
    axes[2].legend()
    
    plt.tight_layout()
    plt.savefig('nuke_observables_plots.png', dpi=150)
    plt.show()

def main():
    # Set up argument parser
    parser = argparse.ArgumentParser(description='Nuclear Observables Calculator')
    parser.add_argument('--yield_kt', type=float, help='Explosion yield in kt')
    parser.add_argument('--hob_m', type=float, help='Height of Burst in meters')
    parser.add_argument('--alt_km', type=float, help='Altitude of Burst in kilometers')
    parser.add_argument('--temp_min', type=float, help='Fireball temperature at thermal minimum (K)')
    parser.add_argument('--t_cloud', type=float, help='Cloud start time in minutes')
    
    args = parser.parse_args()
    
    # Fallback to file reading if CLI arguments are not supplied
    if all(v is None for v in [args.yield_kt, args.hob_m, args.alt_km, args.temp_min, args.t_cloud]):
        input_file = 'nuke_inputs.txt'
        if not os.path.exists(input_file):
            print(f'Error: {input_file} not found and no CLI arguments provided.')
            return
        with open(input_file, 'r') as f:
            yield_kt = float(f.readline().strip())
            hob_m = float(f.readline().strip())
            alt_km = float(f.readline().strip())
            temp_min = float(f.readline().strip())
            t_cloud = float(f.readline().strip())
    else:
        # Use parsed arguments with defaults for optional unspecified ones
        yield_kt = args.yield_kt if args.yield_kt is not None else 100.0
        hob_m = args.hob_m if args.hob_m is not None else 150.0
        alt_km = args.alt_km if args.alt_km is not None else 5.0
        temp_min = args.temp_min if args.temp_min is not None else 1500.0
        t_cloud = args.t_cloud if args.t_cloud is not None else 1.0
    
    # Boundary validation checks
    if yield_kt <= 0.0:
        raise ValueError('Explosion yield must be strictly positive (Y > 0 kt).')
    if hob_m < 0.0:
        raise ValueError('Height of burst (HOB) cannot be negative.')
    if alt_km < 0.0:
        raise ValueError('Altitude cannot be negative.')
    if temp_min <= 0.0:
        raise ValueError('Fireball minimum temperature must be positive.')
    if t_cloud < 0.0:
        raise ValueError('Cloud start time cannot be negative.')
        
    alt_ft = km_to_ft(alt_km)
    print(f'Loaded Scenario: Yield={yield_kt} kt, HOB={hob_m} m, Alt={alt_km} km ({alt_ft:.1f} ft)')
    
    # Calculations
    shob, shob_regime, shob_desc = calculate_shob(yield_kt, hob_m)
    r_tmin_val = radius_tmin(yield_kt)
    tmin_fa, tmin_sfc, tmin_val = time_tmin(yield_kt, r_tmin_val, shob, alt_ft)
    pmin, pmin_w = power_tmin(r_tmin_val, temp_min)
    
    r_break_fa, r_break_sfc, r_break_val = radius_breakaway(yield_kt, shob)
    t_break_fa, t_break_sfc, t_break_val = time_breakaway(yield_kt, r_break_val, r_break_fa, r_break_sfc, alt_ft)
    p_break, p_break_w, p_break_fa_w, p_break_sfc_w = power_breakaway(r_break_val, r_break_fa, r_break_sfc, temp_min)
    
    rhorat, n_scaleheights = density_ratio_calc(alt_ft)
    p2max, p2max_w, p2max_fa_w, p2max_sfc_w = power_t2max(yield_kt, rhorat, shob)
    t2max, t2max_fa, t2max_sfc = time_t2max(yield_kt, rhorat, shob)
    r_shock = shock_radius_t2(yield_kt, t2max, alt_ft)
    
    f_partition = double_interpolate_partition(alt_ft, yield_kt)
    shock_p = 0.85 - f_partition
    
    h_fallout = (180. * FT_TO_M_FACTOR) * (yield_kt ** 0.4)
    h_sfc = (350. * FT_TO_M_FACTOR) * (yield_kt ** (1.0 / 3.0))
    h_mls = (800. * FT_TO_M_FACTOR) * (yield_kt ** (1.0 / 3.0))
    h_cs = (hob_m / 1000.0) + (4.5 * FT_TO_M_FACTOR) * (yield_kt ** 0.22)
    dH_ct = (2.0 * FT_TO_M_FACTOR) * (yield_kt ** 0.2)
    
    # File Outputs
    with open('nuke_outputs.txt', 'w') as f:
        f.write('Nuclear Observables Output File\n')
        f.write(f'Yield (kt)              {yield_kt}\n')
        f.write(f'HOB (m)                 {hob_m}\n')
        f.write(f'Alt (km)                {alt_km}\n')
        f.write(f'SHOB              {shob} m/(kt^(1/3))\n')
        f.write(f'SHOB regime       {shob_regime}\n')
        f.write(f'R_Tmin            {r_tmin_val} m\n')
        f.write(f'Tmin              {tmin_val} msec\n')
        f.write(f'Pmin              {pmin_w:E} W\n')
        f.write(f'R_Tbreakaway      {r_break_val} m\n')
        f.write(f'Tbreakaway        {t_break_val} msec\n')
        f.write(f'Pbreakaway        {p_break_w:E} W\n')
        f.write(f'P2_max            {p2max_w:E} W\n')
        f.write(f'T2max             {t2max * 1000.0} msec\n')
        f.write(f'Rshock_T2         {r_shock} m\n')
        f.write(f'Thermal Partition {f_partition}\n')
        f.write(f'Shock Partition   {shock_p}\n')
        f.write(f'H_fallout         {h_fallout} m\n')
        f.write(f'H_sfc             {h_sfc} m\n')
        f.write(f'H_mls             {h_mls} m\n')
        f.write(f'H_cs              {h_cs} km\n')
        if yield_kt >= 2.0:
            f.write(f'dH_ct >= 2 kt {dH_ct} km\n')
        for t in range(int(t_cloud), 11):
            d_c = 0.65 * (t ** (3./7.)) * (yield_kt ** (2. * math.log10(t) / 7.))
            f.write(f't = {t} D_cloud = {d_c}\n')

    with open('fb_char.txt', 'w') as f:
        f.write('Fireball Characteristics Output File\n')
        f.write(f'SHOB                   {shob} m/(kt^(1/3))\n')
        f.write(f'R_Tmin                 {r_tmin_val} m\n')
        f.write(f'Tmin                   {tmin_val} msec\n')
        f.write(f'Pmin                   {pmin_w:E} W\n')
        f.write(f'R_Tbreakaway           {r_break_val} m\n')
        f.write(f'Tbreakaway             {t_break_val} msec\n')
        f.write(f'Pbreakaway             {p_break_w:E} W\n')
        f.write(f'P2max                  {p2max_w:E} W\n')
        f.write(f'T2max                  {t2max * 1000.0} msec\n')
        f.write(f'Rshock_T2              {r_shock} m\n')

    with open('atmos_model.txt', 'w') as f:
        f.write('Atmospheric Model Output File\nUsing continuous atmospheric model for scaling\n')
        f.write(f'rhorat is: {rhorat}\n')
        f.write(f'number of scale heights: {n_scaleheights}\n')
        f.write(f'thermal partition is: {f_partition}\n')
        f.write(f'shock partition is: {shock_p}\n')

    with open('fall_out.txt', 'w') as f:
        f.write(f'Late-Time Effects Output File\nHOB                   {hob_m} m\n')
        f.write(f'HOB must be at least {h_fallout} m to avoid local fallout\n')
        f.write(f'Since HOB is {"greater or equal" if hob_m >= h_fallout else "less"} than H_fallout, local fallout is {"avoided" if hob_m >= h_fallout else "expected"}\n')
        f.write(f'H_fallout             {h_fallout} m\n')
        f.write(f'HOB must be at least {h_sfc} m for the fireball to not contact the surface\n')
        f.write(f'Since HOB is {"greater or equal" if hob_m >= h_sfc else "less"} than H_sfc, the fireball {"does not contact" if hob_m >= h_sfc else "contacts"} the ground\n')
        f.write(f'H_sfc                 {h_sfc} m\n')
        f.write(f'HOB must be at least {h_mls} m for there to be zero mass loading in the cloud stem\n')
        f.write(f'Since HOB is {"greater or equal" if hob_m >= h_mls else "less"} than H_mls, there {"will be no" if hob_m >= h_mls else "will be"} mass loading\n')
        f.write(f'H_mls                 {h_mls} m\n')
        f.write(f'H_cs                  {h_cs} km\n')
        if yield_kt >= 2.0:
            f.write(f'dH_ct >= 2 kt     {dH_ct} km\n')
        for t in range(int(t_cloud), 11):
            d_c = 0.65 * (t ** (3./7.)) * (yield_kt ** (2. * math.log10(t) / 7.))
            f.write(f't = {t} D_cloud = {d_c}\n')

    with open('rtvar_out.txt', 'w') as f:
        f.write('Radius vs Time Outputs: 1) R_Tmin, 2) Tmin, 3) R_Tbreakaway, 4) T_breakaway, 5) T2max, 6) Rshock_T2\n')
        f.write(f'R_Tmin               {r_tmin_val} m\n')
        f.write(f'Tmin                 {tmin_val} msec\n')
        f.write(f'R_Tbreakaway         {r_break_val} m\n')
        f.write(f'Tbreakaway           {t_break_val} msec\n')
        f.write(f'T2max                {t2max * 1000.0} msec\n')
        f.write(f'Rshock_T2            {r_shock} m\n')

    with open('fa_si_comp.txt', 'w') as f:
        f.write('Free air vs surface limit comparison output file\n')
        f.write(f'Yield               {yield_kt}\n')
        f.write(f'HOB                 {hob_m}\n')
        f.write(f'Alt                 {alt_km}\n')
        f.write(f'SHOB                 {shob}\n')
        f.write(f'SHOB regime          {shob_regime}\n')
        f.write(f'R_Tmin               {r_tmin_val}\n')
        f.write(f'Tmin_fa              {tmin_fa}\n')
        f.write(f'Tmin_sfc             {tmin_sfc}\n')
        f.write(f'Tmin                 {tmin_val}\n')
        f.write(f'Pmin                 {pmin_w:E}\n')
        f.write(f'R_Tbreakaway_fa      {r_break_fa}\n')
        f.write(f'R_Tbreakaway_sfc     {r_break_sfc}\n')
        f.write(f'R_Tbreakaway         {r_break_val}\n')
        f.write(f'Tbreakaway_fa        {t_break_fa}\n')
        f.write(f'Tbreakaway_sfc       {t_break_sfc}\n')
        f.write(f'Tbreakaway           {t_break_val}\n')
        f.write(f'Pbreakaway_fa        {p_break_fa_w:E}\n')
        f.write(f'Pbreakaway_sfc       {p_break_sfc_w:E}\n')
        f.write(f'Pbreakaway           {p_break_w:E}\n')
        f.write(f'P2max_fa             {p2max_fa_w:E} W\n')
        f.write(f'P2max_sfc            {p2max_sfc_w:E} W\n')
        f.write(f'P2max                {p2max_w:E} W\n')
        f.write(f'T2max_fa             {t2max_fa * 1000.0}\n')
        f.write(f'T2max_sfc            {t2max_sfc * 1000.0}\n')
        f.write(f'T2max                {t2max * 1000.0}\n')

    print("\nSTOP all done NUKEOBS run complete. Files written successfully!")
    
    # Run Visualizations
    try:
        generate_plots(yield_kt, hob_m, tmin_val, r_tmin_val, pmin_w, t_break_val, r_break_val, p_break_w, t2max * 1000.0, r_shock, p2max_w, t_cloud)
        generate_partition_grid_plot(yield_kt, alt_ft)
        generate_hob_regimes_plot(yield_kt, hob_m)
    except Exception as ex:
        print(f'Plotting skipped/failed: {ex}')

if __name__ == '__main__':
    main()
