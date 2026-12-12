t = 0:0.01:0.1;
x = -1:0.01:1;
y = -1:0.01:1;
z = -1:0.01:1;

res   = zeros(1, 8);
phase = -pi:0.01:pi;
for i = 1:numel(phase)
    r = residual(phase(i));
    for m = 1:numel(r)
        if abs(r(m)) > abs(res(1, m))
            res(1, m) = r(m);
        end
    end
end


function r = residual(phase)

sin_phase  = sin(phase);
cos_phase  = cos(phase);
cos_2phase = cos_phase * cos_phase - sin_phase * sin_phase;

nufac    = 1.0;
kfac     = 1;
omegafac = 1;

rho         = 2. + 0.1 * sin_phase;
vel         = [rho - 1.; 2. * rho - 4.; -3. * rho + 5.];
nu_tilde    = nufac * 0.1 * cos_phase;
k           = kfac * (2. + 0.1 * cos_phase);
omega       = 3. + 0.2 * sin_phase * cos_phase;
omega_tilde = omegafac * log(omega);
%omega_tilde = omegafac * omega;

drho_dt            = -0.2 * pi * cos_phase;
dE_dt              = 2 * rho * drho_dt;
dvel_dt            = [drho_dt; 2 * drho_dt; -3 * drho_dt];
dnu_tilde_dt       = nufac * 0.2 * pi * sin_phase;
dk_dt              = kfac * 0.2 * pi * sin_phase;
domega_tilde_dt    = omegafac * -0.4 * pi / omega * cos_2phase;
%domega_tilde_dt = -0.4 * pi * cos_2phase * omegafac;

drhovel_dt         = dvel_dt * rho + drho_dt * vel;
drhonu_tilde_dt    = dnu_tilde_dt * rho + drho_dt * nu_tilde;
drhok_dt           = dk_dt * rho + drho_dt * k;
drhoomega_tilde_dt = domega_tilde_dt * rho + drho_dt * omega_tilde;

dE_nok_dt = dE_dt - drhok_dt;

r = [drho_dt; drhovel_dt(1); drhovel_dt(2); drhovel_dt(3); dE_dt; drhonu_tilde_dt; drhok_dt; drhoomega_tilde_dt];

end