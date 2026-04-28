# Nuclear Detonation Observables Version 6
# Equations Derived from Glasstone and Dolan (1977), Ch 2 and Ch 7, EM-1 (unclassified only),
# and LANL's Unclassified Absolute Energy Scale Report (Eilers, 1999)
# C.J. Miko    CAO 14 June 2025
# Current Line Count: 814 Lines
# applicable for 0 - ~30 km altitude

# need to add plotting functions for Pmin, Tmin, Pbreakaway, Tbreakaway, P2max, and T2max

# Importing math
import math

# Defining global variables
pi       = math.pi      # pi
e        = math.e       # e
s        = 5.670374e-8  # Stefan-Boltzmann Constant W/(m^2*K^-4)
ktj      = 2.39006e-13  # kT/J
ktsw     = 4.184e12     # kt/sec to W
rho_0    = 1.225e-3     # ambient air density in gm / cm^3
rho_0_gl = 1.225        # ambient air denity in gm / l ... 1 gm/l = 1 kg/m^3
H_km     = 8.           # scale height of atmos in km
ftkm     = 3280.8399    # feet per km
mft      = 0.3048       # meters per foot
H_ft     = ftkm * H_km  # scale height of atmosphere in ft
K        = 1.189e-8     # constant K used in phi^5 relation
C        = 2.90e7       # constant for Wien's Displacement Law (angstroms * K)

# atmospheric density table - for reference only
# Altitude   rho_ratio
# rhorat15 = 0.63
# rhorat20 = 0.53
# rhorat25 = 0.45
# rhorat30 = 0.37
# rhorat35 = 0.31
# rhorat40 = 0.24
# rhorat45 = 0.19
# rhorat50 = 0.15
# rhorat55 = 0.12
# rhorat60 = 0.095
# rhorat65 = 0.075
# rhorat70 = 0.059
# rhorat75 = 0.046
# rhorat80 = 0.036
# rhorat85 = 0.028
# rhorat90 = 0.022
# rhorat95 = 0.017
# rhorat100 = 0.014

# altitude density table displayed as a list - table 7.85 in Glasstone and Dolan
# displays approx atmospheric density compared to sea-level
# starts at 15000 ft (index 0) and increments in 5000-ft intervals to 100000 ft
# assumes atmospheric density ratio is unchanged up to 15000 ft
rhorat_list = [0.63, 0.53, 0.45, 0.37, 0.31, 0.24, 0.19, 0.15, 0.12, 0.095,
               0.075, 0.059, 0.046, 0.036, 0.028, 0.022, 0.017, 0.014]

# altitude list used for thermal partition table
alt_list = [15000., 20000., 25000., 25000., 30000., 35000., 40000., 45000.,
            50000., 55000., 60000., 65000., 70000., 75000., 80000., 85000.,
            90000., 100000.]

# yield list used for thermal partition table
yld_list = [1., 10., 100., 1000., 10000.]

# thermal partition table - table 7.88 in Glasstone and Dolan
#               total yield (kt)
# HOB   1       10      100     1000    10000
# 0     0.35    0.35    0.35    0.35    0.35
# 15    0.35    0.35    0.35    0.35    0.35
# 20    0.35    0.36    0.39    0.41    0.43
# 30    0.35    0.36    0.39    0.41    0.43
# 40    0.35    0.36    0.38    0.40    0.42
# 50    0.35    0.36    0.38    0.40    0.42
# 60    0.35    0.37    0.38    0.40    0.42
# 70    0.36    0.37    0.39    0.40    0.42
# 80    0.37    0.38    0.39    0.41    0.43
# 90    0.38    0.39    0.40    0.41    0.43
# 100   0.40    0.40    0.41    0.42    0.45

# thermal partition table represented as a list
f_list = [0.35, 0.36, 0.39, 0.41, 0.43, 0.35, 0.36, 0.39, 0.41, 0.43, 0.35, 0.36, 0.38, 0.40, 0.42,
          0.35, 0.36, 0.38, 0.40, 0.42, 0.35, 0.37, 0.38, 0.40, 0.42, 0.36, 0.37, 0.39, 0.40, 0.42,
          0.37, 0.38, 0.39, 0.41, 0.43, 0.38, 0.39, 0.40, 0.41, 0.43, 0.40, 0.40, 0.41, 0.42, 0.45]


#######################

# Defining functions used in calculations

# Opening input deck and output files
def rdinput(basename):

    # defining input deck file path
    nuke_inputs = open(basename + 'nuke_inputs.txt', 'r')

    # assigning input variables
    Y = float(nuke_inputs.readline())
    HOB = float(nuke_inputs.readline())
    Alt = float(nuke_inputs.readline())
    Tm = float(nuke_inputs.readline())
    temp2 = float(nuke_inputs.readline())
    t_c = float(nuke_inputs.readline())

    # Closing input deck
    nuke_inputs.close()

    # Opening output file and writing first line
    nuke_outputs = open('nuke_outputs.txt', 'a')
    nuke_outputs.write(f"Nuclear Observables Output File\n")

    # Writing initial inputs to output file
    nuke_outputs.write(f"Yield (kt)             {Y}\n")
    nuke_outputs.write(f"HOB (m)                {HOB}\n")
    nuke_outputs.write(f"Alt (km)               {Alt}\n")

    # Opening fireball characteristics file and writing first line
    fb_char = open('fb_char.txt', 'a')
    fb_char.write(f"Fireball Characteristics Output File\n")

    # Opening atmospheric model output file and writing first line
    atmos_model = open('atmos_model.txt', 'a')
    atmos_model.write(f"Atmospheric Model Output File\n")

    # Opening effects file and writing first line
    fall_out = open('fall_out.txt', 'a')
    fall_out.write(f"Late-Time Effects Output File\n")

    # Opening Radius vs Time file
    rtvar_out = open('rtvar_out.txt', 'a')
    rtvar_out.write(f"Radius vs Time Outputs: 1) R_t_min, 2) t_min_phi, 3) R_breakaway, 4) t_break_phi, 5) t_max, 6) R_T2_phi\n")

    return Y, HOB, Alt, Tm, temp2, t_c, nuke_outputs, rtvar_out, fb_char, atmos_model, fall_out

#### SHOB, power, temperature, and breakaway functions:

# function to convert from km to feet - necessary to perform calculations using present tables
def km_to_ft(Alt):

    # convert altitude from km to ft
    Alt_ft = ftkm * Alt

    return Alt_ft

# Defining SHOB function
def SHOB_calc(Y, HOB):

    SHOB = HOB / (Y**(1/3))

    print(f"SHOB is {SHOB:.3f} m/kt^(1/3)")

    if (0 <= SHOB < 4):
        SHOB_regime = 1
        print(f"SHOB is in regime 1 - Tmin will be delayed and T2max will be degraded")
    elif (4 <= SHOB < 22):
        SHOB_regime = 2
        print(f"SHOB is in regime 2 - Tmin will be delayed and T2max will be degraded")
    elif (22 <= SHOB < 54):
        SHOB_regime = 3
        print(f"SHOB is in regime 3 - late-time T2max effects")
    elif (54 <= SHOB < 122):
        SHOB_regime = 4
        print(f"SHOB is in regime 4 - late-time fireball will be perturbed from spherical shape")
    elif (SHOB >= 122):
        SHOB_regime = 5
        print(f"Free air regime - ground reflections do not perturb fireball before buoyant forces act")
    else:
        print(f"Error in SHOB calculation")

    fb_char.write(f"SHOB (m/kT^(1/3))           {SHOB:.3f}\n")

    nuke_outputs.write(f"SHOB (m/kT^(1/3))      {SHOB:.3f}\n")
    nuke_outputs.write(f"SHOB regime            {SHOB_regime}\n")

    return SHOB, SHOB_regime

# Defining radius at thermal minimum function
def R_tmin_calc(Y, SHOB):

    R_tmin = (90. * mft) * Y**(2. / 5.)

    print(f"Radius at thermal minimum is {R_tmin:.3f} m  *note: only valid for low-altitude bursts")

    fb_char.write(f"R_t_min (m)                 {R_tmin:.3f}\n")
    rtvar_out.write(f"R_t_min (m)               {R_tmin:.3f}\n")
    nuke_outputs.write(f"R_t_min (m)            {R_tmin:.3f}\n")

    return R_tmin

# Defining time of thermal minimum based on fireball radius function - uses phi5 method
def tmin_phi_calc(Y, R_tmin, SHOB):

    # first have to find ambient air density in g/l at altitude of burst
    rho_gl = rho_0_gl * e**(-Alt_ft / H_ft)
    # print("rho is ", rho_gl)

    # Start with point-source energy release using a constant gamma-law EOS for air
    # Y = rho_0_gl*G(gam)*R_dot^2*R^3, where R_dot = (n*R)/t
    # Y = rho_0_gl*G(gam)*((n*R)/t)^2*R^3
    # Y = rho_0_gl*G(gam)*((n^2*R^5)/t^2)
    # Set R = D/2, so
    # Y = ((rho_0_gl*G(gam)*n^2)/32)*(D^5/t^2)
    # Set K = ((G(gam)*n^2)/32) and phi = (D/t^(2/5))
    # Y = rho_0_gl*K*phi^5
    # Rearrange to get t = ((rho_0_gl*K*R^5)/(Y))^(1/2)
    # As a result,
    tmin_phi_fa  = ((rho_gl * K * (2. * R_tmin)**5.) / (Y))**(1. / 2.)
    tmin_phi_sfc = ((rho_gl * K * (2. * R_tmin)**5.) / (2. * Y))**(1. / 2.)  # Hilbun's first rule for surface bursts

    # linear interpolation to determine Tmin between free air
    # and surface-interacting equations
    # may not be bulletproof, aka linear interpolation may not be the overall best method
    SHOB_fa = 122.

    if SHOB < 122.:
        qa = SHOB / SHOB_fa
        qam = 1. - qa
    elif SHOB >= 122.:
        qa = 1.
        qam = 0.

    # print('qa is: ', qa)

    tmin_phi = qa * tmin_phi_fa + qam * tmin_phi_sfc  # in msec

    # convert to sec
    tmin_phi = tmin_phi / 1000.

    print(f"Time of thermal minimum based on fireball radius and phi5 method is {tmin_phi:.3f} sec  *note: only valid for low-altitude bursts")

    fb_char.write(f"t_min_phi (s)               {tmin_phi:.3f}\n")
    rtvar_out.write(f"t_min_phi (s)             {tmin_phi:.3f}\n")
    nuke_outputs.write(f"t_min_phi (s)          {tmin_phi:.3f}\n")

    return tmin_phi

# Defining power at t_min function - Glasstone and Dolan 7.83
def Pmin_calc(R_tmin):

    Pmin = ktj * 4. * pi * s * Tm**4. * (R_tmin**2.)

    Pmin_W = ktsw * Pmin

    print(f"Power at thermal minimum is {Pmin:.3f} kt/s  *note: only valid for low-altitude bursts\n"
          f"and temp defined at thermal min as {Tm:.1f} K")
    
    print(f"Power at thermal minimum is {Pmin_W:.3e} W  *note: only valid for low-altitude bursts\n"
          f"and temp defined at thermal min as {Tm} K")

    nuke_outputs.write(f"P_min (kt/s)           {Pmin:.3f}\n")
    fb_char.write(f"P_min (W)                   {Pmin_W:.3e}\n")
    nuke_outputs.write(f"P_min (W)              {Pmin_W:.3e}\n")

    return Pmin, Pmin_W

# Defining wavelength of maximum radiation emission at tmin function
def lambdamax_tmin_calc(Tm):

    lambdamax_tmin = C / Tm  # angstroms

    lambdamax_tmin = 0.1 * lambdamax_tmin  # nm

    lambdamax_tmin_um = 0.001 * lambdamax_tmin  # microns

    print(f"Wavelength of maximum radiation emission at tmin is {lambdamax_tmin:.1f} nm")
    print(f"Wavelength of maximum radiation emission at tmin is {lambdamax_tmin_um:.3f} microns")

    nuke_outputs.write(f"lambdamax_tmin (nm)    {lambdamax_tmin:.3f}")
    fb_char.write(f"lambdamax_tmin (nm)         {lambdamax_tmin:.3f}")

    return lambdamax_tmin

# Defining radius at breakaway function
# uses a linear interpolation between free air and surface contact bursts as defined in Glasstone and Dolan (1977)
def R_breakaway_calc(Y, SHOB):

    # radius at breakaway for free air burst and surface burst
    R_breakaway_fa  = (110. * mft) * Y**(2. / 5.)
    R_breakaway_sfc = (145. * mft) * Y**(2. / 5.)

    # linear interpolation to determine radius at breakaway between free air
    # and surface-interacting equations
    # may not be bulletproof, aka linear interpolation may not be the overall best method
    SHOB_fa = 122.

    if SHOB < 122.:
        qa = SHOB / SHOB_fa
        qam = 1. - qa
    elif SHOB >= 122.:
        qa = 1.
        qam = 0.

    # print('qa is: ', qa)

    R_breakaway = qa * R_breakaway_fa + qam * R_breakaway_sfc

    print(f"Radius at breakaway is {R_breakaway:.3f} m  *note: only valid for low-altitude bursts")

    fb_char.write(f"R_breakaway (m)             {R_breakaway:.3f}\n")
    rtvar_out.write(f"R_breakaway (m)           {R_breakaway:.3f}\n")
    nuke_outputs.write(f"R_breakaway (m)        {R_breakaway:.3f}\n")

    return R_breakaway

# Defining time of thermal minimum based on fireball radius function - uses phi5 method
def tbreak_phi_calc(Y, R_breakaway):

    # first have to find ambient air density in g/l at altitude of burst
    rho_gl = rho_0_gl * e**(-Alt_ft / H_ft)
    # print("rho is ", rho_gl)

    # Start with point-source energy release using a constant gamma-law EOS for air
    # Y = rho_0_gl*G(gam)*R_dot^2*R^3, where R_dot = (n*R)/t
    # Y = rho_0_gl*G(gam)*((n*R)/t)^2*R^3
    # Y = rho_0_gl*G(gam)*((n^2*R^5)/t^2)
    # Set R = D/2, so
    # Y = ((rho_0_gl*G(gam)*n^2)/32)*(D^5/t^2)
    # Set K = ((G(gam)*n^2)/32) and phi = (D/t^(2/5))
    # Y = rho_0_gl*K*phi^5
    # Rearrange to get t = ((rho_0_gl*K*R^5)/(32*Y))^(1/2)
    # As a result,
    tbreak_phi = ((rho_gl * K * (2. * R_breakaway)**5.) / (Y))**(1. / 2.)  # in msec

    # convert to sec
    tbreak_phi = tbreak_phi / 1000.

    print(f"Time of breakaway based on fireball radius and phi5 method is {tbreak_phi:.3f} sec  *note: only valid for low-altitude bursts")

    fb_char.write(f"t_break_phi (s)             {tbreak_phi:.3f}\n")
    rtvar_out.write(f"t_break_phi (s)           {tbreak_phi:.3f}\n")
    nuke_outputs.write(f"t_break_phi (s)        {tbreak_phi:.3f}\n")

    return tbreak_phi

# Defining power at t_min function - Glasstone and Dolan 7.83
def Pbreak_calc(R_breakaway):

    Pbreakaway = ktj * 4. * pi * s * Tm**4. * (R_breakaway**2.)

    Pbreakaway_W = ktsw * Pmin

    print(f"Power at breakaway is {Pbreakaway:.3f} kt/s  *note: only valid for low-altitude bursts\n"
          f"and temp defined at thermal min as {Tm:.1f} K")
    
    print(f"Power at breakaway is {Pbreakaway_W:.3e} W  *note: only valid for low-altitude bursts\n"
          f"and temp defined at thermal min as {Tm} K")

    nuke_outputs.write(f"Pbreakaway (kt/s)      {Pbreakaway:.3f}\n")
    fb_char.write(f"Pbreakaway (W)              {Pbreakaway_W:.3e}\n")
    nuke_outputs.write(f"Pbreakaway (W)         {Pbreakaway_W:.3e}\n")

    return Pbreakaway, Pbreakaway_W

#### atmospheric model functions:

# Defining atmospheric density ratio finding function for continuous atmospheric model
def findrhorat_cont(Alt_ft):

    rho = rho_0 * e**(-Alt_ft / H_ft)

    rhorat = rho/rho_0
    print(f"rhorat is: {rhorat:.4f}")
    atmos_model.write(f"rhorat is:              {rhorat:.4f}\n")

    return rhorat

# Define power at second max function taking into account atnospheric density function
def P2max_calc(Y, rhorat, SHOB):

    P2max_fa  = (3.56 * Y**0.59) / ((rhorat)**0.45)    # kt/sec
    P2max_sfc = (3.56 * (Y/2.)**0.59) / ((rhorat)**0.45)    # kt/sec, Hilbun's rule for surface bursts

    # linear interpolation to determine power at second max between free air
    # and surface-interacting equations
    # may not be bulletproof, aka linear interpolation may not be the overall best method
    SHOB_fa = 122

    if SHOB < 122:
        qa = SHOB/SHOB_fa
        qam = 1 - qa
    elif SHOB >= 122:
        qa = 1
        qam = 0

    # print('qa is: ', qa)

    P2max = qa*P2max_fa + qam*P2max_sfc

    P2max_W = ktsw*P2max

    print(f"Power output at second max is {P2max:.3f} kt/s")

    print(f"Power output at second max is {P2max_W:.3e} W")

    nuke_outputs.write(f"P2_max (kt/s)          {P2max:.3f}\n")
    fb_char.write(f"P2_max (W)                  {P2max_W:.3e}\n")
    nuke_outputs.write(f"P2_max (W)             {P2max_W:.3e}\n")

    return P2max, P2max_W

# Define time of second max function taking into account atmospheric density function
def t2max_calc(Y, rhorat, SHOB):

    t2max_fa  = (0.038 * Y**0.44) * ((rhorat)**0.36)    # sec
    t2max_sfc = (0.038 * (Y/2.)**0.44) * ((rhorat)**0.36)    # sec, Hilbun's rule for surface bursts

    # linear interpolation to determine time of second max between free air
    # and surface-interacting equations
    # may not be bulletproof, aka linear interpolation may not be the overall best method
    SHOB_fa = 122

    if SHOB < 122:
        qa = SHOB/SHOB_fa
        qam = 1 - qa
    elif SHOB >= 122:
        qa = 1
        qam = 0

    # print('qa is: ', qa)

    t2max = qa*t2max_fa + qam*t2max_sfc

    print(f"Time of second max is {t2max:.4f} seconds")

    # convert to ms for output file
    t2max_ms = t2max*1000

    fb_char.write(f"t2_max (s)                  {t2max:.4f}\n")
    rtvar_out.write(f"t2_max (s)                {t2max:.4f}\n")
    nuke_outputs.write(f"t2_max (s)             {t2max:.3f}\n")

    return t2max

# Define shock radius at T2 function using phi5 method
def R_shock_t2max_calc(Y, t):

    # first have to find ambient air density in g/l at altitude of burst
    rho_gl = rho_0_gl*e**(-Alt_ft/H_ft)
    # print("rho is ", rho_gl)

    # Next, convert t (s) to t (ms) by multiplying by 1000
    tms = t * 1000.

    # Start with point-source energy release using a constant gamma-law EOS for air
    # Y = rho_0_gl*G(gam)*R_dot^2*R^3, where R_dot = (n*R)/t
    # Y = rho_0_gl*G(gam)*((n*R)/t)^2*R^3
    # Y = rho_0_gl*G(gam)*((n^2*R^5)/t^2)
    # Set R = D/2, so
    # Y = ((rho_0_gl*G(gam)*n^2)/32)*(D^5/t^2)
    # Set K = ((G(gam)*n^2)/32) and phi = (D/t^(2/5))
    # Y = rho_0_gl*K*phi^5
    # Solve for Radius to get
    R_t2max_phi = ((Y * tms**2.) / (32. * rho_gl * K))**(1. / 5.)

    print(f"Estimated shock radius at T2 is: {R_t2max_phi:.3f} m")

    fb_char.write(f"R_T2_phi (m)                {R_t2max_phi:.3f}\n")
    rtvar_out.write(f"R_T2_phi (m)              {R_t2max_phi:.3f}\n")
    nuke_outputs.write(f"R_T2_phi (m)           {R_t2max_phi:.3f}\n")    

    return R_t2max_phi

# Defining wavelength of maximum radiation emission at tmin function
def lambdamax_t2max_calc(temp2):

    lambdamax_t2max = C / temp2  # angstroms

    lambdamax_t2max = 0.1 * lambdamax_t2max  # nm

    lambdamax_t2max_um = 0.001 * lambdamax_t2max  # microns

    print(f"Wavelength of maximum radiation emission at t2max is {lambdamax_t2max:.1f} nm")
    print(f"Wavelength of maximum radiation emission at t2max is {lambdamax_t2max_um:.3f} microns")

    nuke_outputs.write(f"lambdamax_t2max (nm)   {lambdamax_t2max:.3f}")
    fb_char.write(f"lambdamax_t2max (nm)        {lambdamax_t2max:.3f}")

    return lambdamax_t2max

# Defining power at T2 function - using Stefan-Boltzmann Equation. Not valid because shock is not
# luminous at this point
def powerT2(R):

    P_T2 = ktj * 4. * pi * s * temp2**4. * R**2.

    P_T2_W = ktsw * P_T2

    print(f"Power at T2 is {P_T2:.3f} kt/s and temp defined as {temp2:.1f} K")

    print(f"Power at T2 is {P_T2_W:.3e} W and temp defined as {temp2:.1f} K")

    nuke_outputs.write(f"P_T2 (kt/s)            {P_T2:.3f}\n")
    nuke_outputs.write(f"P_T2 (W)               {P_T2_W:.3e}\n")    

    return P_T2, P_T2_W

# Defining function to find thermal partition
def dblintrp_f_partition(Alt_ft):

    if Alt_ft < 20000:
        f = 0.35
        print(f"no interpolation performed since altitude < 20000 ft; thermal partition is: {f:.3f}")
        atmos_model.write(f"no interpolation performed since altitude < 20000 ft; thermal partition is: {f:.3f}\n")

    elif Alt_ft >= 20000:
        indexa = 5*int((Alt_ft - 20000)/10000)
        print(f"indexa on partition table is: {indexa}")
        atmos_model.write(f"indexa on partition table is: {indexa}\n")
        indexb = int(5 + indexa)
        print(f"indexb on partition table is: {indexb}")
        atmos_model.write(f"indexb on partition table is: {indexb}\n")
        qa = (Alt_ft%10000)/10000
        qam = 1. - qa
        print(f"qa is: {qa} and qam is: {qam}")
        atmos_model.write(f"qa is: {qa} and qam is: {qam}\n")

        logy = math.log10(Y)
        print(f"the log base 10 value of the yield is logy = {logy}")
        atmos_model.write(f"the log base 10 value of the yield is logy = : {logy}\n")
        qy = logy%1
        print(f"qy is: {qy}")
        atmos_model.write(f"qy is: {qy}\n")
        qym = 1. - logy%1
        print(f"qym is: {qym}")
        atmos_model.write(f"qym is: {qym}\n")

        indexa = int(indexa + (logy - logy%1))
        print(f"indexa on partition table is: {indexa}")
        atmos_model.write(f"indexa on partition table is: {indexa}\n")
        indexb = int(5 + indexa)
        print(f"indexb on partition table is: {indexb}")
        atmos_model.write(f"indexb on partition table is: {indexb}\n")

        indexc = int(indexa + 1)
        print(f"indexc on partition table is: {indexc}")
        atmos_model.write(f"indexc on partition table is: {indexc}\n")
        indexd = int(indexb + 1)
        print(f"indexd on partition table is: {indexd}")
        atmos_model.write(f"indexd on partition table is: {indexd}\n")

        falt1 = qam*f_list[indexa] + qa*f_list[indexb]
        print(f"linear interpolation of partition through altitude 1 is: {falt1}")
        atmos_model.write(f"linear interpolation of partition through altitude 1 is: {falt1}\n")

        falt2 = qam*f_list[indexc] + qa*f_list[indexd]
        print(f"linear interpolation of partition through altitude 2 is: {falt2}")
        atmos_model.write(f"linear interpolation of partition through altitude 2 is: {falt2}\n")

        f = qym*falt1 + qy*falt2
        print(f"thermal partition is:           {f:.3f}")
        atmos_model.write(f"thermal partition is: {f:.3f}\n")

    nuke_outputs.write(f"Thermal Partition (f)  {f:.3f}\n")

    return f

# Defining shock partition function
def shock_part(f):

    # thermal + shock = 0.85, so
    shock_p = 0.85 - f

    print(f"shock partition is: {shock_p:.3f}")
    atmos_model.write(f"shock partition is:     {shock_p:.3f}\n")

    nuke_outputs.write(f"Shock Partition        {shock_p:.3f}\n")

    return shock_p

# Defining initial and delayed radiation function
def tot_partitions(Y, f, shock_p):

    # calculate total (fission) yield, including delayed radiation
    Y_total = Y / 0.90  # 90% of total yield is prompt, 10% is delayed

    # calculate blast yield
    Y_blast = shock_p * Y_total
    print(f"Blast yield calculated from total yield is {Y_blast:.3f} kt")

    # calculate thermal yield
    Y_thermal = f * Y_total
    print(f"Thermal radiation yield calculated from total yield is {Y_thermal:.3f} kt")

    # calculate initial nuclear radiation yield
    Y_irad = 0.05 * Y_total
    print(f"Initial nuclear radiation yield calculated from total yield is {Y_irad:.3f} kt")

    # calculate delayed nuclear radiation yield
    Y_drad = 0.10 * Y_total
    print(f"Delayed nuclear radiation yield calculated from total yield is {Y_drad:.3f} kt")

    # check to ensure energy is conserved
    Y_check = 0.90 * (Y_blast + Y_thermal + Y_irad + Y_drad)  # factor of 0.90 because 10% of yield is delayed
    print(f"Check on Energy partition calculation: Y_check = {Y_check:.3f} kt")

    # write outputs to files
    nuke_outputs.write(f"Blast Yield (kt)       {Y_blast:.3f}\n")
    nuke_outputs.write(f"Thermal Yield (kt)     {Y_thermal:.3f}\n")
    nuke_outputs.write(f"Initial Rad Yield (kt) {Y_irad:.3f}\n")
    nuke_outputs.write(f"Delayed Rad Yield (kt) {Y_drad:.3f}\n")
    nuke_outputs.write(f"Y_check (kt)           {Y_check:.3f}\n")

    return Y_blast, Y_thermal, Y_irad, Y_drad

#### fallout/effects functions:

# Defining fallout function
def fallout(Y):

    H_fallout = (180. * mft)* Y**(2. / 5.)

    print(f"HOB must be at least {H_fallout:.3f} m to avoid local fallout")
    fall_out.write(f"HOB must be at least {H_fallout:.3f} m to avoid local fallout\n")

    # Printing if there will be local fallout
    if (HOB >= H_fallout):
        print(f"Since HOB is greater or equal to H_fallout, local fallout is avoided")
        fall_out.write(f"Since HOB is greater or equal to H_fallout, local fallout is avoided\n")
    elif (HOB < H_fallout):
        print(f"Since HOB is less than H_fallout, there is local fallout")
        fall_out.write(f"Since HOB is less than H_fallout, there is local fallout\n")

    fall_out.write(f"H_fallout (m)              {H_fallout:.3f}\n")
    nuke_outputs.write(f"H_fallout (m)          {H_fallout:.3f}\n")

    return H_fallout

# Defining HOB for which fireball no longer has contact with surface (EM-1)
def sfc_contact(Y):

    H_sfc = (350. * mft) * Y**(1. / 3.)

    print(f"HOB must be at least {H_sfc:.3f} m for the fireball to not contact the surface")
    fall_out.write(f"HOB must be at least {H_sfc:.3f} m for the fireball to not contact the surface\n")

    # printing if the fireball will contact the surface
    if (HOB >= H_sfc):
        print(f"Since HOB is greater than or equal to H_sfc, the fireball does not contact the ground")
        fall_out.write(f"Since HOB is greater than or equal to H_sfc, the fireball does not contact the ground\n")
    elif (HOB < H_sfc):
        print(f"Since HOB is less than H_sfc, the fireball will contact the surface")
        fall_out.write(f"Since HOB is less than H_sfc, the fireball will contact the surface\n")

    fall_out.write(f"H_sfc (m)                  {H_sfc:.3f}\n")
    nuke_outputs.write(f"H_sfc (m)              {H_sfc:.3f}\n")

    return H_sfc

# Defining HOB for which there is zero soil mass loading in the cloud stem (EM-1)
def mass_loading(Y):

    H_mls = (800. * mft) * Y**(1. / 3.)

    print(f"HOB must be at least {H_mls:.3f} m for there to be zero mass loading in the cloud stem")
    fall_out.write(f"HOB must be at least {H_mls:.3f} m for there to be zero mass loading in the cloud stem\n")

    # printing if there will be mass loading in the cloud stem
    if (HOB >= H_mls):
        print(f"Since HOB is greater than or equal to H_mls, there will be no mass loading in the cloud stem")
        fall_out.write(f"Since HOB is greater than or equal to H_mls, there will be no mass loading in the cloud stem\n")
    elif (HOB < H_mls):
        print(f"Since HOB is less than H_mls, there will be mass loading in the cloud stem")
        fall_out.write(f"Since HOB is less than H_mls, there will be mass loading in the cloud stem\n")

    fall_out.write(f"H_mls (m)                  {H_mls:.3f}\n")
    nuke_outputs.write(f"H_mls (m)              {H_mls:.3f}\n")

    return H_mls

# Defining cloud top stabilization height (EM-1)
def H_cloudstable(HOB, Y):

    H_cs = HOB + (4.5 * mft) * Y**0.22

    print(f"Cloud top at stabilization height is {H_cs:.3f} km")

    fall_out.write(f"H_cs (km)                  {H_cs:.3f}\n")
    nuke_outputs.write(f"H_cs (km)              {H_cs:.3f}\n")

    return H_cs

# Defining cloud thickness from cloud top (EM-1), for Y >= 2 kT only
def H_cloudthick(Y):

    dH_ct = (2. * mft) * Y**(1. / 5.)

    # printing result if Y >= 2 kT and else statement
    if (Y >= 2.):
        print(f"Thickness of the cloud from the cloud top is {dH_ct:.3f} km")
        fall_out.write(f"dH_ct (km) >= 2 kt     {dH_ct:.3f}\n")
        nuke_outputs.write(f"dH_ct (km) >= 2 kt {dH_ct:.3f}\n")
    elif (Y < 2.):
        print(f"Yield is less than 2 kT and thus cloud thickness will not be appreciable")
        fall_out.write(f"Yield is less than 2 kT and thus cloud thickness will not be appreciable\n")

    return dH_ct

# Defining cloud diameter (EM-1) for t <= 10 min
def D_cloud(t_c, Y):

    tcbeg = int(t_c)

    for t in range(tcbeg, 11):
        D_c = 0.65 * (t**(3. / 7.)) * Y**((2. * math.log10(t) / 7.))
        print(f"cloud diameter at time {t:.1f} min is {D_c:.3f} km")
        fall_out.write(f"D_cloud (km)  t (min) = {t:.1f}      {D_c:.3f}\n")
        nuke_outputs.write(f"D_cloud (km)  t (min) = {t:.1f}  {D_c:.3f}\n")

    return D_c

##############################################
# Main Program
##############################################

# Opening input deck
basename = '/Users/julie/Desktop/Projects/NUKEOBS_v6/'

Y, HOB, Alt, Tm, temp2, t_c, nuke_outputs, rtvar_out, fb_char, atmos_model, fall_out = rdinput(basename)

# Calling function to convert altitude in km to altitude in ft
Alt_ft = km_to_ft(Alt)

# Printing yield and HOB
print(f"For yield: {Y} kt, HOB: {HOB} m, and altitude: {Alt_ft} ft")

# Running calculations for a yield, HOB, and altitude

# Performing scaled HOB and fireball evolution characteristics
print(f"\nRunning calculations for scaled HOB and fireball evolution characteristics")

# Calling SHOB function
SHOB, SHOB_regime = SHOB_calc(Y, HOB)

# Calling radius at thermal function
R_tmin = R_tmin_calc(Y, SHOB)

# Calling time at R function for thermal minimum
tmin_phi = tmin_phi_calc(Y, R_tmin, SHOB)

# Calling power at thermal minimum function
Pmin, Pmin_W = Pmin_calc(R_tmin)

# Calling max wavelength at Pmin function
lambdamax_tmin = lambdamax_tmin_calc(Tm)

# Calling radius at breakaway function
R_breakaway = R_breakaway_calc(Y, SHOB)

# Calling time at R function for breakaway
tbreak_phi = tbreak_phi_calc(Y, R_breakaway)

# Calling power at breakaway function
Pbreakaway, Pbreakaway_W = Pbreak_calc(R_breakaway)

# Performing atmospheric model calculations to find P_max, t_max, and radius at P_max
print(f"\nRunning calculations to find second thermal pulse characteristics, thermal partition, and shock partition")

print(f"using continuous atmospheric model for scaling")
atmos_model.write(f"using continuous atmospheric model for scaling\n")

# continuous exponential atmospheric model - finding rho ratio
rhorat = findrhorat_cont(Alt_ft)

# Calling power at T2 function
P2max, P2max_W = P2max_calc(Y, rhorat, SHOB)

# Calling time of T2 function
t2max = t2max_calc(Y, rhorat, SHOB)

# Calling R at T2 function
R_t2max_phi = R_shock_t2max_calc(Y, t2max)

# Calling max wavelength at t2max function
lambdamax_t2max = lambdamax_t2max_calc(temp2)

# Calling P at T2 function - Stefan-Boltzmann equation from phi5 method - deprecated
P_T2, P_T2_W = powerT2(R_t2max_phi)

# thermal partition calculations
f = dblintrp_f_partition(Alt_ft)

# shock partition calculations
shock_p = shock_part(f)

# neutron, prompt gamma, and delayed gamma partition calculation
Y_blast, Y_thermal, Y_irad, Y_drad = tot_partitions(Y, f, shock_p)

# Performing late-time effects calculations
print(f"\nRunning calculations to find late-time effects")

# Calling fallout function and printing result
H_fallout = fallout(Y)

# calling fireball surface contact function and printing result
H_sfc = sfc_contact(Y)

# calling soil mass loading function and printing result
H_mls = mass_loading(Y)

# calling cloud top at stabilization height
H_cs = H_cloudstable(Y, HOB)

# calling cloud thickness function
dH_ct = H_cloudthick(Y)

# calling cloud diameter function
D_c = D_cloud(t_c, Y)

# Closing output files
nuke_outputs.close()
fb_char.close()
atmos_model.close()
fall_out.close()
rtvar_out.close()

# printing statement once complete
print(f"STOP all done NUKEOBS run complete")