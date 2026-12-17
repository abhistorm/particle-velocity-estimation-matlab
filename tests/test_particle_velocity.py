import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/"src"))
import numpy as np
from particle_velocity import *

def test_terminal_velocity_scales_with_diameter_squared():
    v1=terminal_velocity(10e-6); v2=terminal_velocity(20e-6)
    assert abs(v2/v1-4)<1e-9
def test_terminal_velocity_positive_small():
    assert 0<terminal_velocity(5e-6)<0.01
def test_relaxation_time_positive():
    assert drag_relaxation_time(50e-6)>0
def test_simulate_decays_toward_target():
    v=simulate_particle(20,50e-6,np.array([0,0.01,0.1,1.0]))
    assert v[0]==20 or abs(v[0]-20)<1e-9
    assert v[-1]<v[1]<v[0]
def test_time_of_flight():
    assert time_of_flight_velocity(0.05,0.0025)==20
def test_time_of_flight_rejects_zero():
    try:
        time_of_flight_velocity(1,0); assert False
    except ValueError: pass
