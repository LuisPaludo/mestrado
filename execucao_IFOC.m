% close all;
clear all;
close all;
clc;

%% Parâmetros da Simulação

f = 10000;                                     % Frequencia de amostragem do sinal
Tsc = 1/f;                                     % Periodo de amostragem do sinal
p = 10;                                        % Numero de partes que o intervalo discreto e dividido
h = Tsc/p;                                     % Passo de amostragem continuo
Tsimu = 1;                                    % Tempo de Simulação
Np = Tsimu/Tsc;                                % Número de Pontos (vetores)

%% Parâmetros do Motor

Polos = 8;                                   % Numero de polos
Vf = 220;
frequencia = 60;                             % Frequência elétrica nominal
% Rs = 0.6759;                                 % Resistência do estator
Lls = 0.0041;
% Lls = 0.00280;                               % Indutância de dispersão dos enrolamentos do estator
% Lm = 0.0387;                                 % Indutância mútua dos enrolamentos - estator/estator - estator/rotor - rotor/rotor
Lm = 0.1132;
Llr = Lls;                               % Indutância de dispersão dos enrolamentos do rotor
Lr = Lm + Llr;                               % Indutância dos enrolamentos do rotor
Ls = Lm + Lls;                               % Indutância dos enrolamentos do estator
% Rr = 0.2615;                                 % Resistencia do rotor
J =  0.1633;                                 % Inércia do motor
K = 0.12;                                    % Coeficiente de atrito do eixo do motor
weles = 2*pi*frequencia;                     % Velocidade sincrona em radianos elétricos por segundo
wr = 0;                                      % Velocidade inicial
P = 4*736;                                   % Potência do motor

Rs = 5.6014;
Rr = 14.7061;


buffer = 10;

%% Reatâncias para espaço de estados

Xm = weles*Lm;                               % Reatância de magnetização
Xls = weles*Lls;                             % Reatância de dispersão do estator
Xlr = weles*Llr;                             % Reatância de dispersão do rotor
Xml = 1/(1/Xm + 1/Xls + 1/Xlr);

%% Constantes para solução mecânica do motor

A =  - K/J;
B1 =   Polos/(2*J);
B2 = - Polos/(2*J);

%% Ganhos Controladores
% 1696.8194              0      1.3668319      259.29596       13.96912              0
% Geração: 100 Melhor Valor: 1.3562 Melhor Individuo: 1140.7216              0      2.7360757      285.60373     0.40253971              0
% Geração: 100 Melhor Valor: 7.8133 Melhor Individuo: 8364.777      31.419262       9.022495      289.80748      85.198494       87.75967
% Geração: 100 Melhor Valor: 22.1557 Melhor Individuo: 1043.4093       1.312594      71.357879      1052.7372       49.78579      80.287684

KP_w = 24.448362169663746      ;
KI_w =     0.00100;

KP_id = 10.130455702501969 ;
KI_id =   0.001;

KP_iq = 15.736845092824957;
KI_iq =  0.001030701655837;
                                 
% [,,,,,]
%% Inicialização das variaveis

Fqs = 0;
Fds = 0;
Fqr = 0;
Fdr = 0;
Ids = 0;
Ids_atrasado = 0;
Ids_ant = 0;
Iqs = 0;
Iqs_atrasado = 0;
Vq = 0;
Vd = 0;
lambda_dr_est = 0;
theta = 0;
UI_w = 0;
UI_id = 0;
UI_iq = 0;
ialpha_vetor = zeros(1,Np);
ibeta_vetor = zeros(1,Np);
iqs_vetor = zeros(1,Np);
ids_vetor = zeros(1,Np);
Ids_ref_vetor = zeros(1,Np);
Te_vetor = zeros(1,Np);
wrpm_vetor = zeros(1,Np);
wr_vetor = zeros(1,Np);
w_ref_vetor = zeros(1,Np);
t = 0:Tsc:Np*Tsc-Tsc;
Va_vetor = zeros(1,Np);
Vb_vetor = zeros(1,Np);
Vc_vetor = zeros(1,Np);
Vd_vetor = zeros(1,Np);
Vd_est_vetor = zeros(1,Np);
Vq_vetor = zeros(1,Np);
Vq_est_vetor = zeros(1,Np);
lambda_qr_vetor = zeros(1,Np);
lambda_dr_vetor = zeros(1,Np);
lambda_dr_est_vetor = zeros(1,Np);
Ia_vetor = zeros(1,Np);
Ib_vetor = zeros(1,Np);
Ic_vetor = zeros(1,Np);
U_w_vetor = zeros(1,Np);
U_iq_vetor = zeros(1,Np);
U_id_vetor = zeros(1,Np);
e_w_vetor = zeros(1,Np);
e_iq_vetor = zeros(1,Np);
e_id_vetor = zeros(1,Np);
iqs_atrasado_vetor = zeros(1,Np);
ids_atrasado_vetor = zeros(1,Np);

%% Torque de Carga

Tn = P*Polos/(2*weles);

Tl =  Tn*0.75 *100* ((t-0.6).*(t >= 0.6) - (t-0.61).*(t >= 0.61));

%% Corrente Id de referência

lambda_nonminal = 220/(2*pi*frequencia)/(Lm);

Ids_ref = 10*lambda_nonminal * ((t-0).*(t >= 0) - (t-0.1).*(t >= 0.1));

%% Velocidade de Referência

w_nom_ref = 2*pi*60;

w_ref = 2*w_nom_ref * ((t-0.1).*(t >= 0.1) - (t-0.6).*(t >= 0.6));

%% buffer de atraso
% Inicializando buffers para armazenar os valores anteriores
buffer_size = 20;  % Tamanho do atraso (número de amostras)
buffer_index = 1;
Iqs_buffer = zeros(1, buffer_size);
Ids_buffer = zeros(1, buffer_size);

V_lim = 311;

%% Loop Simulação Motor
for k = 1:Np
    %% Estimador de fluxo rotórico e orientação do sist. de referência

    lambda_dr_est = lambda_dr_est*((2*Lr-Tsc*Rr)/(2*Lr+Tsc*Rr)) + Ids_atrasado*((Lm*Rr*Tsc)/(2*Lr+Rr*Tsc)) + Ids_ant*((Lm*Rr*Tsc)/(2*Lr+Rr*Tsc));
    Ids_ant = Ids_atrasado;

    if(lambda_dr_est > 0.1)
        wsl = (Lm*Rr*Iqs_atrasado)/(Lr*lambda_dr_est);
    else
        wsl = 0;
    end

    wr_est = wr + wsl;
    w = wr_est;
    theta = theta + Tsc*w;

    %Velocidade
    e_w = w_ref(k) - wr;
    UI_w = UI_w + e_w*Tsc;
    U_w = KP_w*e_w + KI_w*UI_w;
    iqs_ref = U_w;

    %Servos de corrente
    e_id = Ids_ref(k) - Ids_atrasado;
    UI_id = UI_id + e_id*Tsc;
    U_Id = KP_id*e_id + KI_id*UI_id;

    if(U_Id >= V_lim*sqrt(2))
        U_Id = V_lim*sqrt(2);
    end
    if(U_Id <= -V_lim*sqrt(2))
        U_Id = -V_lim*sqrt(2);
    end

    e_iq = iqs_ref - Iqs_atrasado;
    UI_iq = UI_iq*e_iq*Tsc;
    U_Iq = KP_iq*e_iq + KI_iq*UI_iq;

    if(U_Iq >= V_lim*sqrt(2))
        U_Iq = V_lim*sqrt(2);
    end
    if(U_Iq <= -V_lim*sqrt(2))
        U_Iq = -V_lim*sqrt(2);
    end

    %% Solucionando a EDO eletrica (euler)
    Vq = U_Iq;
    Vd = U_Id;

    %% Calculando as Tensões Va Vb e Vc

    Valfa = Vq*cos(theta) + Vd*sin(theta);
    Vbeta = -Vq*sin(theta) + Vd*cos(theta);

    %Transf. inversa clarke
    Va = Valfa;
    Vb = -0.5*Valfa - sqrt(3)/2*Vbeta;
    Vc = -0.5*Valfa + sqrt(3)/2*Vbeta;


    for ksuper=1:p

        Fqm = Xml/Xls*Fqs + Xml/Xlr*Fqr;
        Fdm = Xml/Xls*Fds + Xml/Xlr*Fdr;

        Fqs = Fqs + h*weles*(Vq - w/weles*Fds - Rs/Xls*(Fqs-Fqm));
        Fds = Fds + h*weles*(Vd + w/weles*Fqs - Rs/Xls*(Fds-Fdm));

        Fqr = Fqr - h*weles*((w-wr)*Fdr/weles + Rr/Xlr*(Fqr-Fqm));
        Fdr = Fdr - h*weles*((wr-w)*Fqr/weles + Rr/Xlr*(Fdr-Fdm));

        Iqs = (Fqs-Fqm)/Xls;
        Ids = (Fds-Fdm)/Xls;

        Te = 3/2*Polos/2*1/weles*(Fds*Iqs - Fqs*Ids);

        % Solução mecânica

        % wr = wr + h*(A*wr + B1*Te + B2*Tl(k));
        wr = wr + h*B1*Te - h*B1*0.5576*sign(wr) + h*B2*Tl(k);
        wrpm = wr*2/Polos*60/(2*pi);

        Iqs = Iqs + 0.5 * randn(size(Iqs));
        Ids = Ids + 0.5 * randn(size(Ids));

    end

    % Extração do valor atrasado do buffer usando o índice circular
    Iqs_atrasado = Iqs_buffer(buffer_index);
    Ids_atrasado = Ids_buffer(buffer_index);

    % Atualiza os buffers nos índices circulares com os novos valores
    Iqs_buffer(buffer_index) = Iqs;
    Ids_buffer(buffer_index) = Ids;

    % Atualiza o índice circular
    buffer_index = mod(buffer_index, buffer_size) + 1;

    iqs_vetor(k) = Iqs;
    iqs_atrasado_vetor(k) = Iqs_atrasado;
    ids_atrasado_vetor(k) = Ids_atrasado;
    ids_vetor(k) = Ids;
    Te_vetor(k) = Te;
    wrpm_vetor(k) = wrpm;
    wr_vetor(k) = wr;
    Vd_vetor(k) = Vd;
    Vq_vetor(k) = Vq;
    lambda_qr_vetor(k) = Fqr/weles;
    lambda_dr_vetor(k) = Fdr/weles;
    lambda_dr_est_vetor(k) = lambda_dr_est;
    U_w_vetor(k) = U_w;
    U_iq_vetor(k) = UI_iq;
    U_id_vetor(k) = UI_id;
    e_w_vetor(k) = e_w;
    e_iq_vetor(k) = e_iq;
    e_id_vetor(k) = e_id;
end
% =========================================================================
% --- 4. PLOTS COMPARATIVOS (Versão com Legenda Robusta) ---
% =========================================================================
disp('Passo 4: Gerando gráficos comparativos...');

figure('Name', 'Análise Dinâmica do Controle IFOC', 'WindowState', 'maximized');
sgtitle('Resposta Dinâmica do Sistema de Controle com Ganhos Otimizados', 'FontSize', 14, 'FontWeight', 'bold');

% --- 1. Gráfico de Velocidade (Posição Superior Esquerda) ---
subplot(4, 1, 1);
% Captura os handles dos plots
h1 = plot(t, wr_vetor, 'b', 'LineWidth', 1.5);
hold on;
h2 = plot(t, w_ref, 'k--', 'LineWidth', 1.5);
hold off;
title('Resposta de Velocidade do Rotor');
xlabel('Tempo (s)');
ylabel('Velocidade (rad/s)');
% Cria a legenda usando os handles
legend([h1, h2], {'Velocidade Simulada (\omega_r)', 'Referência (\omega_{ref})'}, 'Location', 'southeast');
grid on;
box on;

% --- 2. Gráfico de Torque (Posição Superior Direita) ---
subplot(4, 1, 2);
% Captura os handles dos plots
h3 = plot(t, Te_vetor, 'r', 'LineWidth', 1.5);
hold on;
h4 = plot(t, Tl, 'k--', 'LineWidth', 1.5);
hold off;
title('Resposta de Torque');
xlabel('Tempo (s)');
ylabel('Torque (N.m)');
% Cria a legenda usando os handles
legend([h3, h4], {'Torque Eletromagnético (T_e)', 'Torque de Carga (T_L)'}, 'Location', 'southeast');
grid on;
box on;

% --- 3. Gráfico da Corrente Ids (Posição Inferior Esquerda) ---
subplot(4, 1, 3);
% Captura os handles dos plots
h5 = plot(t, ids_vetor, 'Color', [0 0.4470 0.7410], 'LineWidth', 1.5);
hold on;
h6 = plot(t, ids_atrasado_vetor, 'Color', [0.6350 0.0780 0.1840], 'LineWidth', 1.0, 'LineStyle', ':');
hold off;
title('Resposta da Corrente de Eixo Direto (I_{ds})');
xlabel('Tempo (s)');
ylabel('Corrente (A)');
% Cria a legenda usando os handles
legend([h5, h6], {'I_{ds} Simulado', 'I_{ds} Atrasado'}, 'Location', 'northeast');
grid on;
box on;

% --- 4. Gráfico da Corrente Iqs (Posição Inferior Direita) ---
subplot(4, 1, 4);
% Captura os handles dos plots
h7 = plot(t, iqs_vetor, 'Color', [0.4660 0.6740 0.1880], 'LineWidth', 1.5);
hold on;
h9 = plot(t, iqs_atrasado_vetor, 'Color', [0.9290 0.6940 0.1250], 'LineWidth', 1.0, 'LineStyle', ':');
hold off;
title('Resposta da Corrente de Eixo em Quadratura (I_{qs})');
xlabel('Tempo (s)');
ylabel('Corrente (A)');
% Cria a legenda usando os handles
legend([h7, h9], {'I_{qs} Simulado', 'I_{qs} Atrasado'}, 'Location', 'northeast');
grid on;
box on;

disp('Gráficos gerados com sucesso.');