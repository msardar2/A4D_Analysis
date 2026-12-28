clear; clc; close all;
%% =========================================================
%  GIVEN DATA
%% =========================================================
W = 17578; S = 260; b = 27.5; cbar = 10.8; g = 32.1745;
Ixx = 8190; Iyy = 25900; Izz = 29100; Ixz = -1952;
mass = W/g;
T_K = 218.92;                            % standard atmosphere temp at 35,000 ft, Kelvin
T_R = T_K * 9/5;                        % convert to Rankine (imperial)
a_sound = sqrt(1.4 * 1716 * T_R);       % speed of sound, ft/s  (R_imperial = 1716 ft^2/s^2/R)
V0  = 0.6 * a_sound;                    % trim airspeed at M=0.6, ft/s
alpha_trim = 8.8*pi/180;  theta0 = alpha_trim;
cos_th = cos(theta0); sin_th = sin(theta0); tan_th = tan(theta0);
fprintf('V0 = %.4f ft/s,  alpha_trim = %.1f deg\n', V0, alpha_trim*180/pi);

% Normalized longitudinal derivatives
Xu_b=-0.0128; Xa_b=-20.61;  Xde_b= 2.69;
Zu_b=-0.114;  Za_b=-218.3;  Zde_b=-23.73;
Mu_b= 0.0004; Ma_b=-5.402;  Mad_b=-0.160; Mq_b=-0.484; Mde_b=-8.1;

% Normalized lateral derivatives
Yb_b=-60.38; Yda_b=-0.478; Ydr_b=10.46;
Lb_b=-14.24; Lp_b=-0.671; Lr_b= 0.464; Lda_b=7.998; Ldr_b=2.739;
Nb_b= 7.864; Np_b=-0.004; Nr_b=-0.291; Nda_b=-0.139; Ndr_b=-3.517;

% Inertia-coupled (primed) lateral derivatives
Gamma = 1 - Ixz^2/(Ixx*Izz);
Lb_p =(Lb_b +(Ixz/Ixx)*Nb_b)/Gamma;  Lp_p=(Lp_b+(Ixz/Ixx)*Np_b)/Gamma;
Lr_p =(Lr_b +(Ixz/Ixx)*Nr_b)/Gamma;  Lda_p=(Lda_b+(Ixz/Ixx)*Nda_b)/Gamma;
Ldr_p=(Ldr_b+(Ixz/Ixx)*Ndr_b)/Gamma;
Nb_p =(Nb_b +(Ixz/Izz)*Lb_b)/Gamma;  Np_p=(Np_b+(Ixz/Izz)*Lp_b)/Gamma;
Nr_p =(Nr_b +(Ixz/Izz)*Lr_b)/Gamma;  Nda_p=(Nda_b+(Ixz/Izz)*Lda_b)/Gamma;
Ndr_p=(Ndr_b+(Ixz/Izz)*Ldr_b)/Gamma;


Part (i): STATE-SPACE MATRICES
%% =========================================================
%  %  x_lon = [Du/V, Da, q, Dth]^T   u_lon = [Dde]
%  x_lat = [beta, p, r, phi]^T    u_lat = [Dda, Ddr]^T
%
%  A_lon and B_lon are obtained via similarity transform T=diag([V0,1,1,1]):
%    A_DuV = T^-1 * A_DV * T,   B_DuV = T^-1 * B_DV
%  where A_DV is the standard form with DeltaV (ft/s) as first state.
%% =========================================================

% Build standard form first (state: DeltaV in ft/s)
A_DV = [Xu_b,                        Xa_b,                0,           -g*cos_th          ;
        Zu_b/V0,                       Za_b/V0,                1,           -g*sin_th/V0       ;
        Mu_b+Mad_b*(Zu_b/V0),          Ma_b+Mad_b*(Za_b/V0),  Mq_b+Mad_b,  -Mad_b*g*sin_th/V0 ;
        0,                             0,                       1,            0                 ];
B_DV = [Xde_b; Zde_b/V0; Mde_b+Mad_b*(Zde_b/V0); 0];

% Similarity transform to Du/V state: x1 = DeltaV/V0
T_scale = diag([V0, 1, 1, 1]);
A_lon = T_scale \ A_DV * T_scale;   % T^-1 * A_DV * T
B_lon = T_scale \ B_DV;             % T^-1 * B_DV

A_lat = [Yb_b/V0, 0,    -1,     g*cos_th/V0;
         Lb_p,    Lp_p,  Lr_p,  0          ;
         Nb_p,    Np_p,  Nr_p,  0          ;
         0,       1,     tan_th, 0         ];

B_lat = [Yda_b/V0, Ydr_b/V0;
         Lda_p,    Ldr_p   ;
         Nda_p,    Ndr_p   ;
         0,        0       ];

fprintf('\nLongitudinal A matrix:\n'); disp(A_lon);
fprintf('Longitudinal B vector:\n');  disp(B_lon);
fprintf('Lateral A matrix:\n');       disp(A_lat);
fprintf('Lateral B matrix:\n');       disp(B_lat);