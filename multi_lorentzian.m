% import and classify data

data = readtable('Querry-o.csv','VariableNamingRule', 'preserve');
wavelength = data.('wl').*1e-6; % converted to meters
n = data.('n');
k = data.('k');

c = 3e8; % speed of light, m/s
omega = 2*pi*c ./ wavelength; % rad/s

% im trying different methods of interpolation to determine the best
% method 1 (used for the rest of the code)
wl_uni = linspace(min(wavelength),max(wavelength),1000)';
om_uni = interp1(wavelength,omega,wl_uni,'linear');
k_it = interp1(wavelength,k,wl_uni,'linear');
n_it = interp1(wavelength,n,wl_uni,'linear');

% method 2 (bad)
omega_uni = linspace(min(omega),max(omega),1000)';
k_interp = interp1(omega,k,omega_uni,'linear');
n_interp = interp1(omega,n,omega_uni,'linear');

% method 3 (alright but not as good as 1)
omga_uni = logspace(log10(min(omega)),log10(max(omega)),1000)';
k_int = interp1(omega,k,omga_uni,'linear');
n_int = interp1(omega,n,omga_uni,'linear');

% plot to visually judge interpolation quality
figure
subplot(2,2,1)
sgtitle('Visualization of Interpolation Methods in Logspace')
semilogx(omega, k, omega, n)
legend('k','n')
title('raw k v omega')
ylabel('respective values')
xlabel('angular frequency (rad/s)')
subplot(2,2,2)
semilogx(omega_uni, k_interp, 'o', 'markersize', 3)
hold on
semilogx(omega_uni, n_interp, 'x', 'markersize', 3)
legend('k','n')
title('method 2 interp')
ylabel('respective values')
xlabel('angular frequency (rad/s)')
subplot(2,2,3)
semilogx(om_uni,k_it,'o', 'markersize', 3)
hold on
semilogx(om_uni,n_it,'x','markersize',3)
legend('k','n')
title('method 1 interp')
ylabel('respective values')
xlabel('angular frequency (rad/s)')
subplot(2,2,4)
semilogx(omga_uni, k_int,'o', 'markersize',3)
hold on
semilogx(omga_uni,n_int,'x','markersize',3)
legend('k','n')
title('logspace')
ylabel('respective values')
xlabel('angular frequency (rad/s)')
% we will use method 1 based on visual data quality


% guesses [omega, gamma, f] for each oscillator
params0 = [1.18e14, 1.8e12, 2.438e-5, ...
            1.06e14, 9.2e11, 1e-4, ...
            8.14e13, 8.2e11, 1.3e-4, ...
            7.25e13, 8.2e11, 1.4e-5]; % omega, gamma in rad/s

% lorentzian oscillator model 
function y = lorentz(params0, om_uni)
    chi = zeros(size(om_uni)); % initialize chi value for every frequency
    
    % calculate w_p, plasma frequency

    % electron density = (valence e per unit)*atomic density
    % 2 Al (each 3 valence) + 3 O (each 6 valence) = 24 valence
    N_e = 24*2.35e22*1e6; % electron density, m^-3, atomic density via Juodkazis et al
    e = 1.6e-19; % electron charge, coulombs
    eps_0 = 8.854e-12; % permittivity of free space, F/m
    m_e = 9.11e-31; % electron mass, kg
    w_p = sqrt(N_e*e^2 / (eps_0*m_e));

    for j = 1:3:length(params0)
            omega_i = params0(j);
            gamma_i = params0(j+1);
            f_i = params0(j+2);
            chi = chi + (f_i*w_p^2) ./ (omega_i^2 - om_uni.^2 - ...
                2i*gamma_i.*om_uni);
    end
    n = sqrt(chi + 1); % complex refraction
    y = [real(n); imag(n)]; % return modeled n and k values
end

% fitting the model
lower = zeros(size(params0));
upper = inf(size(params0));
fun = @(params0, om_uni) lorentz(params0, om_uni);

% this fits the curve over the whole domain
% target = [n_it; k_it];
% [params_fit, resnorm] = lsqcurvefit(fun, params0, om_uni, target,...
%     lower, upper);

% only fit over IR region where  oscillators are
ir_mask = om_uni <= 2e14;  % rad/s, adjust this cutoff accordingly
target = [n_it(ir_mask); k_it(ir_mask)];
[params_fit, resnorm] = lsqcurvefit(fun, params0, om_uni(ir_mask), target, lower, upper);

% extract data
for i = 1:3:length(params_fit)
    omega_i = params_fit(i);
    lambda_i = 2*pi*c/omega_i;
    gamma_i = params_fit(i+1);
    f_i = params_fit(i+2);
    fprintf('Oscillator %d: omega=%.3e, wavelength=%.3e, gamma=%.3e, f=%.3e\n', (i+2)/3, ...
        omega_i, lambda_i, gamma_i, f_i);
end

% plot fitted data
y_fit = lorentz(params_fit, om_uni);
n_fit = y_fit(1:length(om_uni));
k_fit = y_fit(length(om_uni)+1:end);

% because chi = (n_complex)^2 - 1 = (n + ik)^2 - 1, ...
% chi = (n^2 - k^2 - 1) + (2nk)i
chi_fit_re = n_fit.^2 - k_fit.^2 - 1;
chi_it_re = n_it.^2 - k_it.^2 - 1;
chi_fit_im = 2*n_fit.*k_fit;
chi_it_im = 2*n_it.*k_it;

figure
sgtitle('Multi-Lorentzian Oscillator Fit, Logspace')
subplot(2,2,1)
semilogx(om_uni, n_it, 'g')
hold on
semilogx(om_uni, n_fit, 'r')
xlabel('angular frequency (rad/s)')
ylabel('n values')
legend('Tabulated n', 'Fitted n')

subplot(2,2,2)
semilogx(om_uni, k_it, 'g')
hold on
semilogx(om_uni, k_fit, 'r')
xlabel('angular frequency (rad/s)')
ylabel('k values')
legend('Tabulated k', 'Fitted k')

subplot(2,2,3)
semilogx(om_uni, chi_it_re, 'g')
hold on
semilogx(om_uni, chi_fit_re, 'r')
xlabel('angular frequency (rad/s)')
ylabel('real chi values')
legend('Tabulated chi', 'Fitted chi')

subplot(2,2,4)
semilogx(om_uni, chi_it_im, 'g')
hold on
semilogx(om_uni, chi_fit_im, 'r')
xlabel('angular frequency (rad/s)')
ylabel('imaginary chi values')
legend('Tabulated chi', 'Fitted chi')
%% calculating GVD
% we know that GVD = d^2/dw^2 (n(w)*w/c) = (wl^3/2pi*c^2)(d^2n/dwl^2)

a = 2*pi*c^2; % s^2/m^2, set constant to make it easier later
d2n_dwl2 = gradient(gradient(n_fit, wl_uni), wl_uni); % second derivative of n with respect to wavelength
GVD = (wl_uni.^3 / a) .* d2n_dwl2; % calculate GVD, s^2/m

% GVD at desired wavelength
wl_target = 800; % nm
[~, idx] = min(abs(wl_uni - wl_target*1e-9));
fprintf('GVD @ 800nm: %.3e s^2/m\n', GVD(idx));

% published malitson sellemeier, via refractiveindex.info
wl_um = wl_uni .* 1e6; % convert wl to microns
n_sellemeier = sqrt(1+1.4313493./(1-(0.0726631./wl_um).^2)+0.65054713./...
    (1-(0.1193242./wl_um).^2)+5.3414021./(1-(18.028251./wl_um).^2));
d2n_dwl2_sel = gradient(gradient(n_sellemeier, wl_um), wl_um);
GVD_sellemeier = (wl_um.^3 / a) .* d2n_dwl2_sel .*1e-6; % s^2/m

% GVD at desired wavelength
fprintf('Sellemeier GVD @ 800nm: %.3e s^2/m\n', GVD_sellemeier(idx));
%% check f-sum rule
f_sum = sum(params_fit(3:3:end)); % calculate the sum of oscillator strengths
fprintf('f-sum rule check: %.3e\n', f_sum);