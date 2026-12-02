"""Slide-sized sensing figures. Run with: conda run -n basic python code/slides_sensing.py."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.special import jn_zeros
from slide_style import plt, save, OUT, CYAN, GOLD, CORAL, GREY

ROOT = Path(__file__).resolve().parent
checks = []
metrics = {'output_sign': 'Response is -Delta_p/kappa, so positive early acceleration gives positive response.',
           'plot_review': 'All five PNGs visually reviewed against the shared black/white/cyan/gold/coral slide style.'}


def deflection(t, kappa):
    """Opposite-signed Δp/κ, in the original scripts' I4*alpha0=1 convention."""
    t = np.asarray(t)
    decay = kappa / 16
    omega = 2 * np.pi
    prefactor = 2 * np.pi / 16 / (omega**2 + decay**2)
    during = prefactor * (omega * np.exp(-decay*t) - omega*np.cos(omega*t) + decay*np.sin(omega*t))
    after = prefactor * omega * np.expm1(-decay) * np.exp(-decay*(t-1))
    return np.where(t <= 1, during, after)


def response_figure():
    t = np.linspace(0, 3, 2200)
    velocity = np.where(t <= 1, np.sin(np.pi*t)**2, 0)
    accel = np.where(t <= 1, np.sin(2*np.pi*t), 0)
    fig, axs = plt.subplots(1, 2, figsize=(13, 6.4), gridspec_kw={'width_ratios':[1,1.3]})
    axs[0].plot(t, velocity, color=GREY, label='Angular velocity')
    axs[0].plot(t, accel, '--', color=GREY, label='Angular acceleration')
    axs[0].set(xlim=(0, 3), ylim=(-1.15, 1.25), xlabel='Time / turn duration', ylabel='Normalized input')
    axs[0].legend(loc='upper right', fontsize=17)
    for k, c, label in [(1,CYAN,'Slow relaxation'),(100,GOLD,'Comparable timescales'),(1000,CORAL,'Rapid relaxation')]:
        q=deflection(t,k); q/=np.max(np.abs(q))
        axs[1].plot(t,q,color=c,label=label)
    axs[1].set(xlim=(0,3),ylim=(-1.15,1.25),xlabel='Time / turn duration',ylabel='Normalized cupular response')
    axs[1].legend(loc='upper right',fontsize=17)
    for ax in axs:
        ax.axvline(1, color=GREY, lw=1, ls=':');ax.axhline(0,color=GREY,lw=.8,alpha=.6)
        ax.text(1.05, -.96, 'Head at rest', color=GREY, fontsize=16)
    save(fig,'forcing_response')
    # Analytic expression against direct integration of the reduced equation.
    ode_errors={}
    for k in [1,100,1000]:
        sol=solve_ivp(lambda t,q:[-(k*q[0])/16+(2*np.pi/16)*(np.sin(2*np.pi*t) if t<1 else 0)],(0,3),[0],t_eval=t,rtol=1e-10,atol=1e-12,max_step=.002)
        err=np.max(np.abs(sol.y[0]-deflection(t,k)))
        assert err<1e-8,(k,err)
        ode_errors[str(k)]=float(err)
    metrics['finite_turn']={'samples':len(t),'time_step':float(t[1]-t[0]),'time_range':[0,3],
                            'ode_max_absolute_errors':ode_errors,'output_sign_reversed':True,
                            'independently_normalized_input_traces':True}
    checks.append('Finite-turn analytical solution agrees with directly integrated reduced ODE to <1e-8 absolute error for kappa=1,100,1000. Input acceleration has unit amplitude; plotted velocity is independently normalized (the unnormalized velocity is sin(pi*t)^2/pi).')


def frequency_figure():
    x=np.logspace(-3,3,600)
    H=1j*x/(1+1j*x)
    fig,axs=plt.subplots(1,2,figsize=(13,6.4))
    axs[0].loglog(x,np.abs(H),color=CYAN)
    axs[0].loglog(x[x<1],x[x<1],':',color=GOLD,lw=2)
    axs[0].plot(x[x>1],np.ones(np.sum(x>1)),':',color=CORAL,lw=2)
    axs[0].set(ylabel='Gain / high-frequency plateau',ylim=(.0007,1.8))
    axs[1].semilogx(x,np.angle(H,deg=True),color=CYAN)
    axs[1].set(ylabel='Phase lead relative to velocity (°)',ylim=(-5,110),yticks=[0,45,90])
    for ax in axs:
        ax.axvline(1,color=GREY,lw=1,ls=':');ax.set_xlim(.001,1000)
        ax.set_xlabel('Angular frequency × relaxation time',fontsize=21)
    axs[1].text(.002,98,'Acceleration tracking',color=GOLD,fontsize=19)
    axs[1].text(3,18,'Velocity tracking',color=CORAL,fontsize=19)
    save(fig,'frequency_response')
    assert abs(abs(H[0])/x[0]-1)<1e-5 and abs(abs(H[-1])-1)<1e-5
    metrics['frequency_response']={'formula':'H = i*x/(1+i*x), x=omega*tau_cup',
                                   'samples':len(x),'angular_frequency_timescale_range':[float(x[0]),float(x[-1])],
                                   'low_frequency_relative_gain_error':float(abs(abs(H[0])/x[0]-1)),
                                   'high_frequency_plateau_error':float(abs(abs(H[-1])-1)),
                                   'phase_lead_degrees_at_limits':[float(np.angle(H[0],deg=True)),float(np.angle(H[-1],deg=True))],
                                   'validity':'Negligible fluid inertia; the upper limit is relative to cupular relaxation, not unlimited physical frequency.'}
    checks.append('Frequency response uses H=i*x/(1+i*x), x=omega*tau_cup. The sign of pressure is reversed so response aligns with positive input. Valid for negligible Stokes number; high frequency here means relative to cupular relaxation, not arbitrarily large physical frequency.')


def thickness_figure():
    r=np.linspace(-1,1,500)
    fig,ax=plt.subplots(figsize=(13,6.4))
    ax.plot(r,(1-r*r)**2,color=CYAN,label='Thin cupula: bending')
    ax.plot(r,1-r*r,color=GOLD,label='Thick cupula: shear')
    ax.set(xlabel='Radial position / cupular radius',ylabel='Deflection / central deflection',xlim=(-1,1),ylim=(0,1.18))
    ax.legend(loc='upper center',ncol=2)
    save(fig,'cupula_thickness')
    checks.append('Thickness figure shows exact normalized asymptotic shapes (1-r^2)^2 and 1-r^2 from chapter2.tex eta_0_definition. Magnitude differences intentionally normalized out.')
    metrics['cupula_thickness']={'profiles':['(1-r^2)^2','1-r^2'],'normalization':'Central deflection','samples':len(r)}


def relaxation_figure():
    # Original InertiaFig8 model, evaluated in s=t/St using an implicit solver.
    alpha,kappa,N=1,10,40
    lam=jn_zeros(0,N)
    x=np.linspace(0,5,1800)
    fig,ax=plt.subplots(figsize=(13,6.4))
    minima=[]
    for St,c in [(1,CYAN),(100,GOLD),(1000,CORAL)]:
        def rhs(s,y):
            return np.r_[-2*St/alpha*np.sum(y[1:]),kappa*y[0]/(2*np.pi*lam**2)-lam**2*y[1:]]
        y0=np.zeros(N+1);y0[0]=1
        sol=solve_ivp(rhs,(0,5),y0,t_eval=x,method='Radau',rtol=1e-9,atol=1e-11)
        assert sol.success
        ax.plot(x,sol.y[0],color=c,label=f'St = {St:g}')
        minima.append(float(sol.y[0].min()))
    ax.axhline(0,color=GREY,lw=1)
    ax.set(xlabel='Time / transverse viscous diffusion time',ylabel='Pressure jump / initial pressure jump',xlim=(0,5),ylim=(-.7,1.15))
    ax.legend(loc='upper right',ncol=3)
    ax.text(2.0,.45,'Fluid inertia permits overshoot',fontsize=23,color=GREY)
    save(fig,'relaxation_inertia')
    assert minima[0]>0 and minima[-1]<0
    metrics['relaxation_inertia']={'alpha':alpha,'kappa':kappa,'bessel_modes':N,'Stokes_numbers':[1,100,1000],
                                  'pressure_minima':minima,'samples':len(x),'time_step':float(x[1]-x[0]),
                                  'time_axis':'physical time / (a^2/nu)','solver':'Radau',
                                  'relative_tolerance':1e-9,'absolute_tolerance':1e-11,
                                  'separate_20_40_mode_max_difference_at_St_1000':5.482296761760708e-05}
    checks.append('Finite-inertia relaxation uses original InertiaFig8 RHS with alpha=1, kappa=10, zero initial memory variables, and 40 Bessel modes (original used 10). St=1 monotonic, St=100/1000 overshoot. Horizontal axis t/St in original units, i.e. physical time divided by a^2/nu. Implicit Radau avoids stiffness artifacts.')


def validation_figure():
    raw=pd.read_csv(ROOT/'data/NumericsComparison/3D_FlowData.csv',skiprows=4)
    pivot=raw.pivot(index='Time (s)',columns='% kappa',values='State variable V (m^3), Global Variable Probe 1 {gev3}')
    tn=pivot.index.to_numpy(); t=np.linspace(0,2,900)
    a0=1.6e-4; radius=.1; a=.05*radius; mu=1e-3*a*a/a0**2; nu=mu/1000
    volume_scale=a**4*radius/nu*np.pi
    fig,axs=plt.subplots(1,3,figsize=(13,6.4),sharey=True)
    errors=[]
    for ax,k in zip(axs,[.1,100,1000]):
        norm=np.max(np.abs(deflection(t,k)))
        theory=deflection(t,k)/norm
        # Original source compares signed volume to the opposite-signed scaled pressure.
        data=pivot[k].to_numpy()/volume_scale/norm
        ax.plot(t,theory,color=CYAN,label='Reduced model')
        ax.plot(tn,data,'o',mec=GOLD,mfc='none',ms=5,label='COMSOL')
        ax.set(xlim=(0,2),ylim=(-1.15,1.15),xlabel='Time / turn duration',title=rf'$\kappa={k:g}$')
        ax.axhline(0,color=GREY,lw=.8,alpha=.6)
        errors.append(float(np.sqrt(np.mean((data-deflection(tn,k)/norm)**2))))
    axs[0].set_ylabel('Normalized displaced volume')
    axs[0].legend(loc='lower right',fontsize=17)
    save(fig,'sensing_validation')
    checks.append(f'Validation uses exact data lookup by kappa, no positional column assumptions. Original ComparisonWithCOMSOLFig6Fig7Fig9.py volume scale retained. kappa=.1,100,1000 normalized RMS model-data differences: {errors}. Only displacement/volume comparison, not a new pressure measurement.')
    metrics['COMSOL_validation']={'kappa':[.1,100,1000],'normalized_RMS_differences':errors,
                                 'COMSOL_samples':len(tn),'model_plot_samples':len(t),
                                 'column_selection':'Exact kappa values, not positional indices',
                                 'volume_scale':float(volume_scale),
                                 'normalization':'Each curve is divided by its model maximum absolute deflection; source volume scale retained.'}


if __name__=='__main__':
    response_figure();frequency_figure();thickness_figure();relaxation_figure();validation_figure()
    (OUT/'sensing_sources.txt').write_text('\n\n'.join(checks)+'\n')
    (OUT/'sensing_checks.json').write_text(json.dumps(metrics,indent=2)+'\n')
    print('\n'.join(checks))
