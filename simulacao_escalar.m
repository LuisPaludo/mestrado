%% SCRIPT DE SIMULAÇÃO DE MOTOR COM MODELO DE ATRITO CONSTANTE (COULOMB)
clc; close all;

% =========================================================================
% --- 1. CARREGAR DADOS DE ENTRADA DO ARQUIVO .MAT ---
% =========================================================================
disp('Passo 1: Carregando dados de entrada do arquivo .mat...');
try
    dados = load('dados.mat');
catch ME
    error('Arquivo "dados.mat" não encontrado.');
end
disp('Dados carregados com sucesso.');


f = 10000;                                     % Frequencia de amostragem do sinal
Tsc = 1/f;                                     % Periodo de amostragem do sinal
p = 5;                                        % Numero de partes que o intervalo discreto e dividido
h = Tsc/p;                                     % Passo de amostragem continuo
Tsimu = 1;
Np = Tsimu/Tsc;
% weles = 2*pi*dados.freq_reduzida;
w_base = 2*pi*60;

% Parâmetros do Motor
Polos = 8;

% Rs = 0.6798;
% Rs = exec1_ga_torneio_Blend_uniform.bestSolution(1)
% Rr = 0.2411;
% Rr = exec1_ga_torneio_Blend_uniform.bestSolution(2)
% Lm = 0.0402;
% Lm = exec1_ga_torneio_Blend_uniform.bestSolution(3)
% Lls = 0.0028;'
% Lls = exec1_ga_torneio_Blend_uniform.bestSolution(4)
Llr = Lls;
J =  0.08876;
T_coulomb = 0.5576; % [N.m] - Torque de atrito CONSTANTE (modelo novo e mais preciso)

Tl = 0;

% Constantes para solução mecânica
B1 = Polos/(2*J);
B2 = -Polos/(2*J);

%% Constantes
cB1 = h*B1;
h_wbase = h*w_base;
cRpm = 2/Polos*60/(2*pi);

Lml = 1/(1/Lm + 1/Lls + 1/Llr);
Xls = w_base*Lls;
cXls = 1/Xls;
cTe = 0.75*Polos*1/w_base;

c1 = Lml/Lls;
c2 = Lml/Llr;
c7 = h*Rs/Lls;
c8 = h*Rr/Llr;


% Inicialização de vetores e variáveis de estado
wr_vec = zeros(Np, 1);
wrpm_vec = zeros(Np, 1);
Te_vec = zeros(Np, 1);
Iqs_vec = zeros(Np, 1);
Ids_vec = zeros(Np, 1);
Fqs = 0; Fds = 0; Fqr = 0; Fdr = 0; wr = 0;
idx=1;


for k = 1:Np

    for ksuper=1:p
        idx = p*(k-1) + ksuper;

        % h_weles = h*weles(idx)*0;
        h_weles = h_wbase;

        Fqm = c1*Fqs + c2*Fqr;
        Fdm = c1*Fds + c2*Fdr;

        Fqs = Fqs + h_wbase*dados.vbeta_reduzido(idx) - c7*(Fqs-Fqm);
        Fds = Fds + h_wbase*dados.valpha_reduzido(idx) - c7*(Fds-Fdm);

        Fqr = Fqr + h*wr*Fdr + c8*(Fqm-Fqr);
        Fdr = Fdr - h*wr*Fqr + c8*(Fdm-Fdr);

        Iqs = (Fqs-Fqm)*cXls;
        Ids = (Fds-Fdm)*cXls;

        Te = cTe*(Fds*Iqs - Fqs*Ids);

        % Solução mecânica
        wr = wr + cB1*Te - cB1*T_coulomb*sign(wr);

    end

    % Armazena os resultados
    wr_eletrico_final = wr;
    wr_mecanico_final = wr_eletrico_final * (2/Polos);
    wr_vec(k) = wr_mecanico_final;
    wrpm_vec(k) = wr_mecanico_final * 60 / (2*pi);
    Te_vec(k) = Te;
    Iqs_vec(k) = Iqs;
    Iqs_lab(k) = dados.ibeta_reduzido(idx);
    Ids_lab(k) = dados.ialpha_reduzido(idx);
    Ids_vec(k) = Ids;
    tempo(k) = k*Tsc;

end

% =========================================================================
% --- 5. PLOTS COMPARATIVOS ---
% =========================================================================
disp('Passo 4: Gerando gráficos comparativos...');

% Gráfico de Velocidade e Torque
figure('Name', 'Resultados Mecânicos: Simulado');
% subplot(2,1,1);
plot(tempo, wrpm_vec, 'b', 'LineWidth', 1.5);
xlabel('Tempo [s]'); ylabel('Velocidade [rpm]');
title('Velocidade do Rotor (Simulado)'); grid on;

% Gráfico das Correntes d-q: Simulado vs. Real
figure('Name', 'Resultados Elétricos: Simulado vs. Real');
subplot(2,1,1);
plot(tempo, Iqs_vec, 'b', 'LineWidth', 2, 'DisplayName', 'Iqs Simulado');
hold on;
plot(tempo, Iqs_lab, 'LineWidth', 1.5, 'DisplayName', 'Iqs Real (do .mat)');
hold off;
xlabel('Tempo [s]'); ylabel('Corrente Iqs [A]');
title('Comparação da Corrente Iqs'); grid on; legend('show');

subplot(2,1,2);
plot(tempo, Ids_vec, 'r', 'LineWidth', 2, 'DisplayName', 'Ids Simulado');
hold on;
plot(tempo, Ids_lab, 'LineWidth', 1.5, 'DisplayName', 'Ids Real (do .mat)');
hold off;
xlabel('Tempo [s]'); ylabel('Corrente Ids [A]');
title('Comparação da Corrente Ids'); grid on; legend('show');