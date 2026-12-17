"""Generate synthetic results + figures. All data SYNTHETIC, labelled."""
import sys, pathlib, json
sys.path.insert(0,"src")
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from particle_velocity import terminal_velocity, simulate_particle, drag_relaxation_time
rng=np.random.default_rng(42); out=pathlib.Path("results"); out.mkdir(exist_ok=True)
d_um=np.logspace(0,2,200); vt=[terminal_velocity(d*1e-6) for d in d_um]
plt.figure(figsize=(7,4.5)); plt.loglog(d_um,vt,lw=2); plt.grid(True,which="both",alpha=.3)
plt.xlabel("Particle diameter (microns)"); plt.ylabel("Terminal velocity (m/s)")
plt.title("Stokes terminal velocity (synthetic model)"); plt.tight_layout(); plt.savefig(out/"terminal_velocity.png",dpi=160); plt.close()
t=np.linspace(0,0.05,300)
plt.figure(figsize=(7,4.5))
for d in [5,20,50,100]:
    plt.plot(t*1000,simulate_particle(20,d*1e-6,t),label=f"{d} micron")
plt.xlabel("Time (ms)"); plt.ylabel("Particle velocity (m/s)"); plt.legend(); plt.grid(alpha=.3)
plt.title("Drag deceleration from 20 m/s (synthetic)"); plt.tight_layout(); plt.savefig(out/"drag_deceleration.png",dpi=160); plt.close()
# Kalman velocity meter
true=20+2*np.sin(np.linspace(0,4*np.pi,200)); meas=true+rng.normal(0,0.8,200)
x,P,est=meas[0],1.0,[]
for m in meas:
    P+=0.01; K=P/(P+0.64); x=x+K*(m-x); P=(1-K)*P; est.append(x)
est=np.array(est); rmse_raw=float(np.sqrt(np.mean((meas-true)**2))); rmse_k=float(np.sqrt(np.mean((est-true)**2)))
plt.figure(figsize=(7,4.5)); plt.plot(true,lw=2,label="True (synthetic)"); plt.plot(meas,".",ms=3,label="Velocity-meter readings"); plt.plot(est,lw=2,label="Kalman estimate")
plt.xlabel("Sample"); plt.ylabel("Velocity (m/s)"); plt.legend(); plt.grid(alpha=.3)
plt.title("Kalman-filtered particle velocity (synthetic data)"); plt.tight_layout(); plt.savefig(out/"kalman_velocity_meter.png",dpi=160); plt.close()
# synthetic PIV frames
def frame(shift):
    img=np.zeros((128,128)); pts=rng.integers(20,100,(60,2))
    for y,x in pts:
        yy,xx=np.mgrid[0:128,0:128]; img+=np.exp(-((yy-y-shift[0])**2+(xx-x-shift[1])**2)/8)
    return img
# reuse same points deterministically
rng=np.random.default_rng(7); pts=rng.integers(20,100,(60,2))
def make(dy,dx):
    img=np.zeros((128,128)); yy,xx=np.mgrid[0:128,0:128]
    for y,x in pts: img+=np.exp(-((yy-y-dy)**2+(xx-x-dx)**2)/8)
    return img
fig,ax=plt.subplots(1,2,figsize=(8,4)); ax[0].imshow(make(0,0),cmap="gray"); ax[0].set_title("Frame A (synthetic)")
ax[1].imshow(make(3,6),cmap="gray"); ax[1].set_title("Frame B, +6 px x, +3 px y (synthetic)")
for a in ax: a.axis("off")
plt.tight_layout(); plt.savefig(out/"synthetic_piv_frames.png",dpi=160); plt.close()
res={"data":"SYNTHETIC - generated for pipeline demonstration, not laboratory measurements",
"kalman_rmse_m_s":round(rmse_k,4),"raw_rmse_m_s":round(rmse_raw,4),
"terminal_velocity_10um_m_s":terminal_velocity(10e-6),"terminal_velocity_50um_m_s":terminal_velocity(50e-6),
"relaxation_time_50um_s":drag_relaxation_time(50e-6),"time_of_flight_example_m_s":20.0}
(out/"results.json").write_text(json.dumps(res,indent=2)); print(res)
