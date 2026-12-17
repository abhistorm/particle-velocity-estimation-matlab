"""Particle velocity estimation: synthetic DPI spray / velocity-meter research code.
All data generated here is SYNTHETIC and labelled as such. It demonstrates the
estimation pipeline (drag model, time-of-flight, PIV cross-correlation, Kalman
filtering) and does not reproduce laboratory measurements."""
import numpy as np

def terminal_velocity(diameter_m, rho_p=1300.0, rho_air=1.2, mu=1.85e-5, g=9.81):
    """Stokes terminal velocity (m/s) for a spherical particle."""
    return (rho_p-rho_air)*g*diameter_m**2/(18*mu)

def drag_relaxation_time(diameter_m, rho_p=1300.0, mu=1.85e-5):
    return rho_p*diameter_m**2/(18*mu)

def simulate_particle(v0, diameter_m, t, air_velocity=0.0):
    """Velocity over time under Stokes drag toward air velocity + gravity settling."""
    tau=drag_relaxation_time(diameter_m); vt=terminal_velocity(diameter_m)
    target=air_velocity+vt
    return target+(v0-target)*np.exp(-np.asarray(t)/tau)

def time_of_flight_velocity(distance_m, transit_time_s):
    if transit_time_s<=0: raise ValueError("transit time must be positive")
    return distance_m/transit_time_s

def piv_displacement(frame_a, frame_b, max_shift=20):
    """Estimate integer pixel displacement by normalised cross-correlation (synthetic PIV)."""
    a=np.asarray(frame_a,float); b=np.asarray(frame_b,float)
    a=a-a.mean(); best=None
    for dy in range(-max_shift,max_shift+1):
        for dx in range(-max_shift,max_shift+1):
            shifted=np.roll(np.roll(b,dy,axis=0),dx,axis=1)
            score=float(np.sum(a*(shifted-shifted.mean())))
            if best is None or score>best[0]: best=(score,dx,dy)
    return best[1],best[2]  # dx, dy such that b shifted back aligns with a; displacement = -that
