% 
% % Número de indivíduos na população
popSize = 100;
% 
% % Número de gerações
numGenerations = 100;

% Taxa de crossover
crossoverRate = 0.90;

% Taxa de mutação
mutationRate = 0.15;

% Número de Parâmetros
paramNum = 4;

nome_do_arquivo = 'dados.mat';

% Limites dos parâmetros [Rs, Rr, Lm, Lls, Llr]
paramBounds = [0.01, 15; % Rs (0.6759)
    0.01, 15; % Rr (0.2615)
    0.001, 1; % Lm (0.0387)
    0.0001, 0.1]; % Lls (0.0028)

% Definindo os parâmetros
selectionMethods = {'Torneio', 'Roleta', 'Estoc'};
% selectionMethods = {'Estoc', 'Roleta'};
crossoverMethods = {'Blend', '1P', '2P', 'Uniform'};
% crossoverMethods = {'Blend'};
mutationMethods = {'Uniform', 'Gauss', 'Creep'};
% mutationMethods = {'Gauss', 'Creep'};

% Argumentos adicionais para os métodos de seleção
numExecucoes = 5;

% Arrays para armazenar os dados acumulados
allBestFitness = zeros(numExecucoes, length(selectionMethods) * length(crossoverMethods) * length(mutationMethods));
allExecutionTimes = zeros(size(allBestFitness));
varNames = cell(1, size(allBestFitness, 2));

% Loop para número de execuções
for loopAtual = 1:numExecucoes
    % Resetar índice para nomes das variáveis
    varIndex = 1;

    % Loop para automatizar o processo
    for selIdx = 1:length(selectionMethods)
        for crossIdx = 1:length(crossoverMethods)
            for mutIdx = 1:length(mutationMethods)
                % Criar nome da variável
               varName = sprintf('exec%d_ga_%s_%s_%s', loopAtual, lower(selectionMethods{selIdx}), crossoverMethods{crossIdx}, lower(mutationMethods{mutIdx}));

                % Exibir informações
                disp(['**************** Run: ' num2str(loopAtual) ' -> '  selectionMethods{selIdx} ' + ' crossoverMethods{crossIdx} ' + ' mutationMethods{mutIdx} ' ****************']);

                % Criar e inicializar o objeto GA
                gaObj = GA(popSize, numGenerations, crossoverRate, mutationRate, paramNum, paramBounds, nome_do_arquivo);
                gaObj = gaObj.Initialize;

                % Resolver com os métodos selecionados
                gaObj = gaObj.Solve(selectionMethods(selIdx), crossoverMethods(crossIdx), mutationMethods{mutIdx});

                % Salvar o resultado na variável apropriada
                eval([varName ' = gaObj;']);

                % Salvar o nome da variável e coletar dados
                varNames{varIndex} = varName;
                allBestFitness(loopAtual, varIndex) = gaObj.bestFitness;
                allExecutionTimes(loopAtual, varIndex) = gaObj.executionTime;

                % Incrementar índice para nomes das variáveis
                varIndex = varIndex + 1;
            end
        end
    end
end