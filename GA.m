classdef GA
    properties
        % --- Parâmetros do Algoritmo Genético ---
        popSize {mustBePositive, mustBeInteger}
        numGenerations {mustBePositive, mustBeInteger}
        crossoverRate {mustBePositive, mustBeFloat}
        mutationRate {mustBePositive, mustBeFloat}
        gaussianMutationFactor {mustBeNumeric, mustBeFloat, mustBeNonnegative} = 0.1;

        % --- Configuração do Problema ---
        paramNum {mustBePositive, mustBeInteger}
        paramBounds
        lowerBounds
        upperBounds
        CostFunction

        % --- Estado Interno do AG ---
        generation {mustBeInteger}
        pop
        fitnessScores
        currentBestFitness
        parent1
        parent2

        % --- Dados de Referência (Motor) ---
        i_d
        i_alpha
        i_q
        i_beta
        v_d
        v_alpha
        v_q
        v_beta
        freq_reduzida

        % --- Resultados e Histórico para Análise ---
        bestSolution
        bestFitness
        executionTime
        bestFitnessHistory
        averageFitnessHistory
        bestIndividuals

        % --- Parâmetros da Simulação (Movidos da função de custo) ---
        Tsimu {mustBePositive} = 1;           % Tempo total de simulação (s)
        p_substeps {mustBeInteger} = 5;     % Sub-passos de integração por período Tsc
        frequencia_amostragem {mustBePositive, mustBeInteger} = 10000;

        % --- Parâmetros Físicos do Motor ---
        Polos {mustBePositive, mustBeInteger} = 8;
        f_motor_nom {mustBePositive} = 60;      % Frequência nominal do motor (Hz)
        K_friction {mustBeNonnegative} = 0.00634;
        J_inertia {mustBePositive} = 0.08876;
        T_coulomb {mustBePositive} = 0.5576;
    end

    methods
        % Construtor da classe
        function obj = GA(popSize, numGenerations, crossoverRate, mutationRate, paramNum, paramBounds, nome_arquivo)
            obj.popSize = popSize;
            obj.numGenerations = numGenerations;
            obj.crossoverRate = crossoverRate;
            obj.mutationRate = mutationRate;
            obj.paramNum = paramNum;
            obj.pop = zeros(popSize, paramNum);
            obj.paramBounds = paramBounds;
            obj.lowerBounds = repmat(paramBounds(:,1)', popSize, 1);
            obj.upperBounds = repmat(paramBounds(:,2)', popSize, 1);
            obj.fitnessScores = zeros(popSize, 1);
            obj.bestFitnessHistory = zeros(numGenerations, 1);
            obj.averageFitnessHistory = zeros(numGenerations, 1);
            obj.bestIndividuals = zeros(numGenerations, length(paramBounds));
            obj.generation = 0;

            nome_arquivo_mat = nome_arquivo;
            dados = load(nome_arquivo_mat);
            % obj.i_d = dados.ids_reduzido;
            % obj.i_q = dados.iqs_reduzido;
            % obj.v_d = dados.vds_reduzido;
            obj.v_alpha = dados.valpha_reduzido;
            obj.v_beta = dados.vbeta_reduzido;
            obj.i_alpha = dados.ialpha_reduzido;
            obj.i_beta = dados.ibeta_reduzido;
            % obj.v_q = dados.vqs_reduzido;
            % obj.freq_reduzida = dados.freq_reduzida;

            obj.CostFunction = @obj.f_motor_high_data;

        end

        % Inicializador
        function obj = Initialize(obj)

            % Gerar população inicial
            obj.pop = rand(obj.popSize, obj.paramNum) .* (obj.upperBounds - obj.lowerBounds) + obj.lowerBounds;
            % Inicializar vetor de aptidão
            for i = 1:obj.popSize
                obj.fitnessScores(i) = obj.CostFunction(obj.pop(i,:));
            end
        end

        %% Solvers
        % Solver
        function obj = Solve(obj, selectionArgs, crossoverArgs, mutation)
            tic;
            selection = selectionArgs;
            crossover = crossoverArgs;

            % Loop Principal
            if strcmp(selection, 'Torneio')
                tournamentSize = 3;
            end
            if strcmp(selection, 'Estoc')
                estocSize = 2;
            end
            if strcmp(selection, '')
                disp('Digite o tipo de seleção')
                return
            end

            if strcmp(crossover, 'Blend')
                % disp('Digite o valor de alpha')
                alpha = 0.5;
            end
            if strcmp(crossover, '')
                disp('Selecione um método de crossover')
                return
            end

            if strcmp(mutation, '')
                disp('Selecione um método de mutação')
                return
            end

            for gen = 1:obj.numGenerations
                obj.generation = gen;
                % Aqui, uma nova matriz newPop é criada para armazenar a nova geração de indivíduos.
                % Ela tem o mesmo tamanho que a população atual (pop).
                newPop = zeros(size(obj.pop));  % Inicializar a nova população

                % Este loop itera sobre o tamanho da população (popSize). Em cada iteração, ele
                % seleciona dois pais, aplica o crossover e a mutação para criar um novo indivíduo, e então adiciona este indivíduo à newPop.
                for i = 1:obj.popSize
                    % Seleção
                    % A função de seleção é chamada duas vezes para selecionar dois pais da população atual.
                    if strcmp(selection, 'Torneio')
                        obj.parent1 = obj.tournamentSelection(tournamentSize);
                        obj.parent2 = obj.tournamentSelection(tournamentSize);
                    end

                    if strcmp(selection, 'Roleta')
                        obj.parent1 = obj.rouletteWheelSelection();
                        obj.parent2 = obj.rouletteWheelSelection();
                    end

                    if strcmp(selection, 'Estoc')
                        parents = obj.stochasticUniversalSelection(estocSize);
                        obj.parent1 = parents(1,:);
                        obj.parent2 = parents(2,:);
                    end

                    % Crossover
                    % Aqui, um teste aleatório é feito contra a crossoverRate para decidir se o crossover ocorrerá. Se o crossover ocorrer,
                    % a função onePointCrossover combina os genes dos pais para criar um novo indivíduo (offspring).
                    % Se não, um dos pais é copiado diretamente para a nova população.
                    if rand <= obj.crossoverRate
                        if strcmp(crossover, '1P')
                            offspring = obj.onePointCrossover();
                        end
                        if strcmp(crossover, '2P')
                            offspring = obj.twoPointCrossover();
                        end
                        if strcmp(crossover, 'Uniform')
                            offspring = obj.uniformCrossover();
                        end
                        if strcmp(crossover, 'Blend')
                            offspring = obj.blendCrossover(alpha);
                        end

                    else
                        offspring = obj.parent1; % Sem crossover, copiar o pai diretamente
                    end

                    % Mutação
                    % A função mutate aplica mutações aleatórias ao novo indivíduo, com base na mutationRate. Cada gene tem
                    % uma chance de ser mutado dentro dos limites definidos por paramBounds.
                    if strcmp(mutation, 'Gauss')
                        offspring = obj.gaussianMutate(offspring);
                    end
                    if strcmp(mutation, 'Uniform')
                        offspring = obj.uniformMutate(offspring);
                    end
                    if strcmp(mutation, 'Creep')
                        offspring = obj.creepMutate(offspring);
                    end

                    % Adicionar à nova população
                    % O novo indivíduo é adicionado à nova população.
                    newPop(i, :) = offspring;
                end

                % Avaliar a nova população
                % Após a criação da nova população, cada indivíduo é avaliado pela função de custo f_motor,
                % e os escores de aptidão são atualizados.
                for i = 1:obj.popSize
                    obj.fitnessScores(i) = obj.CostFunction(newPop(i,:));
                end

                % Atualizar a população
                % A população atual é substituída pela nova população.
                obj.pop = newPop;

                % Atualizar métricas
                obj.bestFitnessHistory(gen) = min(obj.fitnessScores);
                obj.averageFitnessHistory(gen) = mean(obj.fitnessScores);

                % Encontrando o melhor indivíduo da geração atual
                [obj.currentBestFitness, bestIdx] = min(obj.fitnessScores);
                obj.bestIndividuals(gen, :) = newPop(bestIdx, :);

                disp(['Geração: ' num2str(gen) ' Melhor Valor: ' num2str(min(obj.fitnessScores)) ' Melhor Individuo: ' num2str(newPop(bestIdx, :))])
            end
            % Encontre o melhor indivíduo após a última geração
            [obj.bestFitness, bestIdx] = min(obj.fitnessScores);
            obj.bestSolution = obj.pop(bestIdx, :);

            % ao final da função, você insere o toc para obter a duração
            elapsedTime = toc;

            % Armazenando o tempo de execução no objeto
            obj.executionTime = elapsedTime;

            disp(['Tempo total de execução: ' num2str(floor(elapsedTime/60)) ' minutos e ' num2str(elapsedTime - floor(elapsedTime/60)*60) ' segundos.']);

        end

        %% Métodos de Seleção
        % Seleção por torneio
        function selected = tournamentSelection(obj, tournamentSize)
            % Objetivo: Selecionar um indivíduo da população (pop) para reprodução.
            % pop: População atual
            % fitnessScores: Vetor de aptidões dos indivíduos
            % tournamentSize: Número de indivíduos em cada torneio

            % Explicação do Método de Seleção por Torneio
            % Em um torneio, um pequeno grupo de indivíduos é escolhido aleatoriamente da população.
            % Dentro deste grupo, o indivíduo com a melhor aptidão é selecionado.
            % Este método permite que indivíduos mais aptos tenham uma maior chance de serem selecionados,
            % mas também oferece a indivíduos menos aptos uma chance de serem escolhidos, mantendo a diversidade genética na população.

            % Escolher aleatoriamente indivíduos para o torneio
            indices = randi(size(obj.pop, 1), tournamentSize, 1);
            tournament = obj.pop(indices, :);
            tournamentFitness = obj.fitnessScores(indices);

            % Encontrar o indivíduo com a melhor aptidão no torneio
            [~, bestIdx] = min(tournamentFitness);
            selected = tournament(bestIdx, :);

            % Vantagens da Seleção por Torneio
            % Simples e Eficiente: É fácil de implementar e computacionalmente eficiente.
            % Pressão Seletiva Ajustável: Alterando o tamanho do torneio (tournamentSize), você pode ajustar a pressão seletiva.
            % Um torneio maior aumenta a pressão seletiva (favorecendo indivíduos mais aptos), enquanto um torneio menor reduz essa pressão.
            % Diversidade Genética: Permite manter uma diversidade genética saudável na população, o que é crucial
            % para a eficácia do algoritmo genético ao longo de múltiplas gerações.
        end

        % Seleção por Roleta
        function selected = rouletteWheelSelection(obj)
            % Objetivo: selecionar indivíduos da população atual de uma maneira que a probabilidade de ser
            % escolhido seja proporcional à aptidão do indivíduo.
            % (Assumindo que menores scores de fitness são melhores)

            % Verifica se a população está vazia
            if isempty(obj.pop)
                error('A população está vazia. Não é possível realizar a seleção.');
            end
            if isempty(obj.fitnessScores)
                error('O vetor de fitnessScores está vazio.');
            end

            currentFitnesses = obj.fitnessScores;

            % --- INÍCIO DO APRIMORAMENTO 1 ---
            % Lidar com fitnessScores originais que são zero para evitar Inf na inversão.
            % Atribui-se um valor muito pequeno para que tenham alta probabilidade de seleção.
            zeroFitnessIndices = (currentFitnesses == 0);
            currentFitnesses(zeroFitnessIndices) = 1e-10; % Valor pequeno positivo
            % --- FIM DO APRIMORAMENTO 1 ---

            % Invertendo as aptidões
            % A inversão é feita para que menores custos resultem em maiores valores de aptidão "ajustada".
            invertedFitnessScores = 1 ./ currentFitnesses;

            % Tratando valores NaN que podem ter surgido de fitnessScores originais NaN ou Inf
            % (Se fitness original era Inf, invertedFitnessScores será 0 aqui, o que é ok)
            % (Se fitness original era NaN, invertedFitnessScores será NaN)
            nanIndices = isnan(invertedFitnessScores);
            invertedFitnessScores(nanIndices) = 1e-12; % Um valor ainda menor para NaNs, dando-lhes chance mínima

            % Calculando a aptidão total "ajustada"
            totalFitness = sum(invertedFitnessScores);

            % --- INÍCIO DO APRIMORAMENTO 2 ---
            % Se totalFitness for zero ou desprezível, todos os indivíduos têm aptidão
            % invertida zero (ou seja, fitness original muito alto/Inf).
            % Neste caso, seleciona-se um indivíduo aleatoriamente.
            if totalFitness <= 1e-9 % Usar uma tolerância para evitar problemas com ponto flutuante
                selectedIdx = randi(size(obj.pop, 1));
            else
                % Probabilidades de seleção
                selectionProbabilities = invertedFitnessScores / totalFitness;

                % Probabilidades cumulativas
                cumulativeProbabilities = cumsum(selectionProbabilities);

                % Pequena correção para garantir que a última probabilidade cumulativa seja 1.0
                % Isso ajuda a evitar problemas de precisão de ponto flutuante.
                if ~isempty(cumulativeProbabilities)
                    cumulativeProbabilities(end) = 1.0;
                end

                % Selecionando um indivíduo
                r = rand; % Número aleatório entre 0 e 1
                selectedIdx = find(cumulativeProbabilities >= r, 1, 'first');

                % Fallback: Se, por alguma razão extremamente rara, selectedIdx estiver vazio
                % (ex: se cumulativeProbabilities fosse todo NaN e não tratado antes),
                % seleciona aleatoriamente.
                if isempty(selectedIdx)
                    warning('Seleção por roleta resultou em índice vazio. Selecionando aleatoriamente.');
                    selectedIdx = randi(size(obj.pop, 1));
                end
            end
            % --- FIM DO APRIMORAMENTO 2 ---

            selected = obj.pop(selectedIdx, :);
        end

        % Seleção Estocástica Universal
        function selected = stochasticUniversalSelection(obj, numSelected)
            % Objetivo: Selecionar 'numSelected' indivíduos da população atual
            % usando Amostragem Universal Estocástica. Este método minimiza o
            % acaso na seleção comparado à roleta, distribuindo as escolhas
            % de forma mais uniforme de acordo com as probabilidades.
            % Assume-se que menores scores de fitness são melhores.

            % Validação de entradas
            if nargin < 2 || ~isnumeric(numSelected) || ~isscalar(numSelected) || numSelected < 0 || floor(numSelected) ~= numSelected
                error('O número de indivíduos a serem selecionados (numSelected) deve ser um inteiro não negativo.');
            end

            if isempty(obj.pop)
                error('A população está vazia. Não é possível realizar a seleção.');
            end
            if isempty(obj.fitnessScores)
                error('O vetor de fitnessScores está vazio.');
            end

            popSize = size(obj.pop, 1);
            if popSize == 0
                error('A população não contém indivíduos.');
            end

            if numSelected == 0
                selected = zeros(0, size(obj.pop, 2)); % Retorna matriz vazia com o número correto de colunas
                return;
            end

            % Garantir que não tentemos selecionar mais indivíduos do que existem (sem reposição implícita aqui)
            % Embora SUS possa, teoricamente, selecionar o mesmo indivíduo múltiplas vezes se sua fatia for grande
            % o suficiente para cobrir múltiplos ponteiros, o 'numSelected' usualmente é para distintos "slots" de pais.
            % Se numSelected > popSize, SUS ainda funcionaria, mas cada indivíduo seria selecionado pelo menos uma vez.
            % Para este contexto, vamos assumir numSelected <= popSize ou que a intenção é amostrar com reposição efetiva.


            currentFitnesses = obj.fitnessScores;

            % 1. Pré-processamento dos Fitness Scores
            % Lidar com fitnessScores originais que são zero para evitar Inf na inversão.
            zeroFitnessIndices = (currentFitnesses == 0);
            currentFitnesses(zeroFitnessIndices) = 1e-10; % Valor pequeno positivo, alta chance

            % Invertendo as aptidões (menor custo original -> maior aptidão invertida)
            invertedFitnessScores = 1 ./ currentFitnesses;

            % Lidar com NaNs que podem ter vindo de fitness original NaN ou Inf
            % (Se fitness original era Inf, invertedFitnessScores é 0, o que é ok)
            % (Se fitness original era NaN, invertedFitnessScores é NaN)
            nanIndices = isnan(invertedFitnessScores);
            invertedFitnessScores(nanIndices) = 1e-12; % Chance mínima para NaNs

            % 2. Cálculo das Probabilidades de Seleção
            totalFitness = sum(invertedFitnessScores);

            selectionProbabilities = zeros(popSize, 1); % Inicializa com zeros

            if totalFitness <= 1e-9 % Se todos os fitness invertidos são desprezíveis
                % Todos os indivíduos são igualmente "ruins" ou indistinguíveis.
                % Atribui probabilidades uniformes.
                if popSize > 0
                    selectionProbabilities(:) = 1 / popSize;
                end
                % E se popSize for 0? Já tratado no início.
            else
                selectionProbabilities = invertedFitnessScores / totalFitness;
            end

            % Probabilidades cumulativas
            cumulativeProbabilities = cumsum(selectionProbabilities);

            % Garantir que a última probabilidade cumulativa seja 1.0
            if ~isempty(cumulativeProbabilities)
                cumulativeProbabilities(end) = 1.0;
            elseif popSize > 0 % Se cumulativeProbabilities está vazia mas deveria haver indivíduos
                % Este caso indica que selectionProbabilities pode ter sido toda NaN ou vazia.
                % Se selectionProbabilities era de zeros, cumsum também será de zeros.
                % Se popSize > 0 e totalFitness era > 1e-9, isso não deveria acontecer.
                % Se totalFitness era <= 1e-9, selectionProbabilities foi uniformizada.
                % Vamos re-uniformizar se chegarmos aqui com cumulativeProbabilities vazia/problemática.
                warning('Probabilidades cumulativas problemáticas. Recorrendo à seleção uniforme para SUS.');
                cumulativeProbabilities = (1:popSize)' / popSize;
            elseif numSelected > 0 % popSize é 0 mas numSelected > 0
                error('Tentando selecionar de uma população vazia após processamento de fitness.');
            end


            % 3. Amostragem Universal Estocástica
            selected = zeros(numSelected, size(obj.pop, 2));

            if popSize == 0 && numSelected > 0
                error('Não é possível selecionar indivíduos de uma população vazia.');
            end
            if popSize == 0 && numSelected == 0
                % Já tratado: retorna matriz vazia.
                return;
            end
            % Se popSize > 0 e cumulativeProbabilities está vazia ou não termina em 1, algo está errado.
            % A lógica acima tenta corrigir isso.

            % Posição inicial do ponteiro e passo
            step = 1 / numSelected;
            % rand() gera um número em (0,1). Multiplicar por step o coloca em (0, step).
            currentPointer = rand() * step;

            idxInCumProb = 1; % Índice para percorrer cumulativeProbabilities eficientemente
            for i = 1:numSelected
                % Avança o ponteiro para a próxima seleção
                % (Para i=1, usa-se o currentPointer inicial)
                if i > 1
                    currentPointer = currentPointer + step;
                end
                % Garante que o ponteiro não exceda 1.0 devido a erros de ponto flutuante
                if currentPointer > 1.0
                    currentPointer = 1.0;
                end

                % Encontra o indivíduo correspondente ao ponteiro atual
                % Otimização para evitar repetidamente `find` do início
                while idxInCumProb <= popSize && cumulativeProbabilities(idxInCumProb) < currentPointer
                    idxInCumProb = idxInCumProb + 1;
                end

                if idxInCumProb > popSize % Se o ponteiro passou do último, seleciona o último
                    selectedIndividualIndex = popSize;
                else
                    selectedIndividualIndex = idxInCumProb;
                end

                % Fallback caso selectedIndividualIndex seja inválido (deve ser raro com as proteções)
                if isempty(selectedIndividualIndex) || selectedIndividualIndex < 1 || selectedIndividualIndex > popSize
                    warning('Índice de seleção inválido na SUS. Selecionando aleatoriamente para este slot.');
                    selected(i, :) = obj.pop(randi(popSize), :);
                else
                    selected(i, :) = obj.pop(selectedIndividualIndex, :);
                end
            end
        end

        % Crossover de um ponto
        function offspring = onePointCrossover(obj)
            % Objetivo: Produzir um novo indivíduo (descendente) a partir de
            %           dois indivíduos existentes (obj.parent1 e obj.parent2)
            %           usando a técnica de crossover de um ponto.
            % Retorna: Um dos dois descendentes gerados, escolhido aleatoriamente.

            % Validação básica dos pais
            if isempty(obj.parent1) || isempty(obj.parent2)
                error('Pais para crossover não definidos ou estão vazios.');
            end
            if length(obj.parent1) ~= length(obj.parent2)
                error('Os pais têm comprimentos de cromossomo diferentes.');
            end

            numGenes = length(obj.parent1);

            % --- APRIMORAMENTO: Tratamento para numGenes <= 1 ---
            % Se não há genes ou apenas um gene, o crossover de um ponto não é aplicável
            % ou não produz variação. Retorna um dos pais aleatoriamente.
            if numGenes <= 1
                if rand < 0.5
                    offspring = obj.parent1;
                else
                    offspring = obj.parent2;
                end
                return; % Sai da função, pois o crossover não pode ser aplicado
            end

            % Escolher um ponto de crossover aleatório entre 1 e (numGenes - 1).
            % Isso garante que o ponto de corte não seja no início ou no final absoluto,
            % permitindo que ambos os pais contribuam com segmentos para os descendentes.
            % randi(IMAX) gera um inteiro entre 1 e IMAX.
            crossoverPoint = randi(numGenes - 1);

            % Criar os dois potenciais descendentes
            % offspring1 herda a primeira parte de parent1 e a segunda de parent2.
            offspring1 = [obj.parent1(1:crossoverPoint), obj.parent2(crossoverPoint + 1:numGenes)];
            % offspring2 herda a primeira parte de parent2 e a segunda de parent1.
            offspring2 = [obj.parent2(1:crossoverPoint), obj.parent1(crossoverPoint + 1:numGenes)];

            % Escolher um dos descendentes aleatoriamente para ser retornado
            if rand < 0.5
                offspring = offspring1;
            else
                offspring = offspring2;
            end
        end

        % Crossover de dois pontos
        function offspring = twoPointCrossover(obj)
            % Objetivo: Produzir um novo indivíduo (descendente) a partir de
            %           dois indivíduos existentes (obj.parent1, obj.parent2)
            %           usando a técnica de crossover de dois pontos.
            % Retorna: Um dos dois descendentes gerados, escolhido aleatoriamente.
            %
            % Nota: O crossover de dois pontos pode ajudar a manter blocos de genes
            %       (schemas) melhor do que o crossover de um ponto em algumas
            %       situações, potencialmente levando a uma melhor exploração.

            % Validação básica dos pais
            if isempty(obj.parent1) || isempty(obj.parent2)
                error('Pais para crossover não definidos ou estão vazios.');
            end
            if length(obj.parent1) ~= length(obj.parent2)
                error('Os pais têm comprimentos de cromossomo diferentes.');
            end

            numGenes = length(obj.parent1);

            % --- APRIMORAMENTO: Tratamento para numGenes < 3 ---
            % O crossover de dois pontos requer pelo menos 3 genes para que seja
            % possível selecionar dois pontos de corte distintos entre os genes.
            % Se numGenes < 3, o crossover de dois pontos não é aplicável da forma padrão.
            % Retorna um dos pais aleatoriamente.
            if numGenes < 3
                % Se numGenes = 2, poderia opcionalmente chamar onePointCrossover como fallback.
                % Se numGenes = 0 ou 1, nenhuma variação de crossover é realmente possível.
                % Para simplificar, se o 2-point não for aplicável, retorna um dos pais.
                if rand < 0.5
                    offspring = obj.parent1;
                else
                    offspring = obj.parent2;
                end
                return; % Sai da função, pois o crossover não pode ser aplicado
            end

            % Escolher dois pontos de crossover aleatórios e distintos.
            % Os pontos de corte estão entre os genes, variando de 1 a (numGenes - 1).
            % Ex: se numGenes = 5, os pontos de corte possíveis são 1, 2, 3, 4.
            % randperm(N, K) seleciona K inteiros únicos de 1 a N.
            % sort() garante que crossoverPoints(1) < crossoverPoints(2).
            crossoverPoints = sort(randperm(numGenes - 1, 2));

            p1 = crossoverPoints(1); % Primeiro ponto de corte
            p2 = crossoverPoints(2); % Segundo ponto de corte

            % Criar os dois potenciais descendentes
            % O segmento entre p1 e p2 (inclusive) é trocado entre os pais.
            % Descendente 1: parent1[1:p1] + parent2[p1+1:p2] + parent1[p2+1:end]
            offspring1 = [obj.parent1(1:p1), ...
                obj.parent2(p1 + 1:p2), ...
                obj.parent1(p2 + 1:numGenes)];

            % Descendente 2: parent2[1:p1] + parent1[p1+1:p2] + parent2[p2+1:end]
            offspring2 = [obj.parent2(1:p1), ...
                obj.parent1(p1 + 1:p2), ...
                obj.parent2(p2 + 1:numGenes)];

            % Escolher um dos descendentes aleatoriamente para ser retornado
            if rand < 0.5
                offspring = offspring1;
            else
                offspring = offspring2;
            end
        end

        % Crossover Uniforme
        function offspring = uniformCrossover(obj)
            % Objetivo: Produzir um novo indivíduo (descendente) a partir de
            %           dois indivíduos existentes (obj.parent1, obj.parent2)
            %           usando crossover uniforme. Para cada gene, decide-se
            %           aleatoriamente de qual pai herdar.
            % Retorna: Um único descendente.
            %
            % Nota: O crossover uniforme é eficaz em manter a diversidade genética,
            %       pois cada gene tem a mesma chance de ser herdado de qualquer
            %       um dos pais. É vantajoso quando a posição dos genes no
            %       cromossomo não é crucial para a aptidão do indivíduo.

            % Validação básica dos pais
            if isempty(obj.parent1) && isempty(obj.parent2)
                % Ambos os pais são vazios.
                numGenes = 0;
            elseif isempty(obj.parent1) || isempty(obj.parent2)
                error('Ambos os pais devem ser fornecidos para crossover (um está vazio).');
            elseif length(obj.parent1) ~= length(obj.parent2)
                error('Os pais têm comprimentos de cromossomo diferentes.');
            else
                numGenes = length(obj.parent1);
            end

            % Se não há genes (pais vazios), retorna um descendente vazio.
            if numGenes == 0
                offspring = []; % Retorna um vetor vazio
                return;
            end

            % --- APRIMORAMENTO: Corrigir dimensão da máscara ---
            % Criar máscara de crossover como um VETOR LINHA, pois os pais são vetores linha.
            % Onde a máscara é true (1), o gene vem de parent1.
            % Onde a máscara é false (0), o gene vem de parent2.
            crossoverMask = rand(1, numGenes) < 0.5;

            % Inicializar o descendente (como vetor linha, assim como os pais)
            offspring = zeros(1, numGenes);

            % Aplicar a máscara para construir o descendente
            % Pega genes de parent1 onde a máscara é true
            offspring(crossoverMask) = obj.parent1(crossoverMask);
            % Pega genes de parent2 onde a máscara é false (ou seja, ~crossoverMask é true)
            offspring(~crossoverMask) = obj.parent2(~crossoverMask);
        end

        % Crossover Blend (BLX - α)
        function offspring = blendCrossover(obj, alpha)
            % Objetivo: Produzir um novo indivíduo (descendente) a partir de
            %           dois indivíduos existentes (obj.parent1, obj.parent2)
            %           usando o método BLX-alpha.
            % alpha: Parâmetro que controla a expansão do intervalo de busca
            %        em torno dos valores dos pais (valor comum: 0.5).
            % Retorna: Um único descendente.

            % Validação básica dos pais
            if isempty(obj.parent1) && isempty(obj.parent2)
                numGenes = 0; % Ambos os pais são vazios
            elseif isempty(obj.parent1) || isempty(obj.parent2)
                error('Ambos os pais devem ser fornecidos para crossover (um está vazio).');
            elseif length(obj.parent1) ~= length(obj.parent2)
                error('Os pais têm comprimentos de cromossomo diferentes.');
            else
                numGenes = length(obj.parent1);
            end

            % Validação do parâmetro alpha
            if ~isscalar(alpha) || ~isnumeric(alpha) || alpha < 0
                error('O parâmetro alpha deve ser um escalar numérico não negativo.');
            end

            if numGenes == 0
                offspring = []; % Retorna um vetor vazio se não há genes
                return;
            end

            % --- Início da Versão Vetorizada ---
            parent1Genes = obj.parent1; % Vetor linha
            parent2Genes = obj.parent2; % Vetor linha

            % Calcular min, max e range para cada par de genes (operações element-wise)
            minValPerGene = min(parent1Genes, parent2Genes);
            maxValPerGene = max(parent1Genes, parent2Genes);
            geneRanges = maxValPerGene - minValPerGene; % d_i = |x_i - y_i|

            % Calcular os limites inferior e superior do intervalo de geração para cada gene
            % Intervalo para cada gene i: [min_i - alpha*d_i, max_i + alpha*d_i]
            lowerIntervalBound = minValPerGene - alpha * geneRanges;
            upperIntervalBound = maxValPerGene + alpha * geneRanges; % Usado para calcular o comprimento

            % Comprimento do intervalo de geração para cada gene
            % Comprimento_i = (max_i + alpha*d_i) - (min_i - alpha*d_i) = d_i + 2*alpha*d_i
            intervalLengthPerGene = geneRanges + 2 * alpha * geneRanges;

            % Gerar os novos valores dos genes para o descendente
            % rand(1, numGenes) gera um valor aleatório em [0,1] para cada gene
            offspring = lowerIntervalBound + rand(1, numGenes) .* intervalLengthPerGene;

            % Garantir que os genes do descendente respeitem os limites globais
            % obj.lowerBounds e obj.upperBounds são inicializados no construtor.
            % Assumimos que a primeira linha contém os limites relevantes.
            if ~isempty(obj.lowerBounds) && ~isempty(obj.upperBounds) && ...
                    size(obj.lowerBounds, 2) >= numGenes && size(obj.upperBounds, 2) >= numGenes

                currentLowerBounds = obj.lowerBounds(1, 1:numGenes);
                currentUpperBounds = obj.upperBounds(1, 1:numGenes);

                offspring = max(offspring, currentLowerBounds); % Aplica limite inferior
                offspring = min(offspring, currentUpperBounds); % Aplica limite superior
            else
                warning('Limites (lowerBounds/upperBounds) ausentes, incompletos ou não definidos no objeto. O descendente não será fixado aos limites.');
            end
            % --- Fim da Versão Vetorizada ---
        end
        %% Métodos de Mutação

        % Mutação Gaussiana
        function mutatedIndividual = gaussianMutate(obj, individual)
            % Objetivo: Introduzir mutações aleatórias em um indivíduo usando uma perturbação gaussiana.
            % individual: Um indivíduo (solução) que será potencialmente mutado.
            % Utiliza obj.mutationRate e obj.paramBounds.
            % Utiliza obj.gaussianMutationFactor para o desvio padrão.

            if isempty(individual)
                mutatedIndividual = [];
                return;
            end

            numGenes = length(individual);
            mutatedIndividual = individual; % Copiar o indivíduo

            % Validar obj.paramBounds (exemplo de verificação)
            if isempty(obj.paramBounds) || size(obj.paramBounds, 1) ~= numGenes || size(obj.paramBounds, 2) ~= 2
                error('GA_V2:gaussianMutate:invalidParamBounds', ...
                    'obj.paramBounds não está definido corretamente ou suas dimensões não correspondem ao numGenes.');
            end

            % Obter o fator para o desvio padrão do objeto, se existir, senão usar um default.
            % (Alternativamente, este fator poderia ser um argumento da função)
            if isprop(obj, 'gaussianMutationFactor') && ~isempty(obj.gaussianMutationFactor)
                mutationStrengthFactor = obj.gaussianMutationFactor;
            else
                mutationStrengthFactor = 0.1; % Valor padrão se a propriedade não existir ou estiver vazia
            end
            if mutationStrengthFactor < 0
                warning('GA_V2:gaussianMutate:negativeFactor', ...
                    'gaussianMutationFactor é negativo, usando seu valor absoluto.');
                mutationStrengthFactor = abs(mutationStrengthFactor);
            end


            for i = 1:numGenes
                if rand <= obj.mutationRate
                    geneLowerBound = obj.paramBounds(i, 1);
                    geneUpperBound = obj.paramBounds(i, 2);

                    if geneLowerBound > geneUpperBound
                        warning('GA_V2:gaussianMutate:invalidGeneBounds', ...
                            'Para o gene %d, o limite inferior (%f) é maior que o superior (%f). A mutação pode ser imprevisível.', ...
                            i, geneLowerBound, geneUpperBound);
                        % Mesmo com aviso, o clamping abaixo ainda tentará forçar para os limites (invertidos).
                    end

                    geneRange = geneUpperBound - geneLowerBound;

                    % Se o range for 0 (geneLowerBound == geneUpperBound), stdDev será 0,
                    % então a mutação não terá efeito (o gene permanece o mesmo). Correto.
                    stdDev = geneRange * mutationStrengthFactor;

                    % Aplicando a mutação gaussiana: adiciona um valor aleatório de uma
                    % distribuição normal com média 0 e desvio padrão 'stdDev'.
                    perturbation = randn * stdDev;
                    mutatedValue = mutatedIndividual(i) + perturbation;

                    % Garantir que o valor mutado respeite os limites definidos
                    mutatedIndividual(i) = max(min(mutatedValue, geneUpperBound), geneLowerBound);
                end
            end
        end

        % Mutação Uniforme
        function mutatedIndividual = uniformMutate(obj, individual)
            % Objetivo: Introduzir mutações aleatórias em um indivíduo, substituindo
            %           o valor de um gene por um novo valor amostrado uniformemente
            %           dentro dos seus limites permitidos.
            % individual: Um indivíduo (solução) que será potencialmente mutado.
            % Utiliza obj.mutationRate e obj.paramBounds.

            if isempty(individual)
                mutatedIndividual = []; % Retorna vazio se o indivíduo de entrada for vazio
                return;
            end

            numGenes = length(individual);
            mutatedIndividual = individual; % Copiar o indivíduo para evitar modificar o original diretamente

            % Validação da estrutura de obj.paramBounds
            if isempty(obj.paramBounds) || size(obj.paramBounds, 1) ~= numGenes || size(obj.paramBounds, 2) ~= 2
                error('GA_V2:uniformMutate:invalidParamBounds', ...
                    'obj.paramBounds não está definido corretamente ou suas dimensões não correspondem ao numGenes.');
            end

            for i = 1:numGenes
                if rand <= obj.mutationRate
                    originalLowerBound = obj.paramBounds(i, 1);
                    originalUpperBound = obj.paramBounds(i, 2);

                    % --- APRIMORAMENTO: Garantir que o limite inferior seja menor ou igual ao superior ---
                    effectiveLowerBound = min(originalLowerBound, originalUpperBound);
                    effectiveUpperBound = max(originalLowerBound, originalUpperBound);

                    if originalLowerBound > originalUpperBound
                        warning('GA_V2:uniformMutate:swappedBounds', ...
                            'Para o gene %d, os limites em obj.paramBounds ([%f, %f]) estavam invertidos. Usando [%f, %f] para mutação.', ...
                            i, originalLowerBound, originalUpperBound, effectiveLowerBound, effectiveUpperBound);
                    end

                    % Gerar um novo valor para o gene uniformemente dentro dos limites [effectiveLowerBound, effectiveUpperBound]
                    if effectiveLowerBound == effectiveUpperBound
                        % Se os limites são efetivamente os mesmos, o valor do gene não muda (está fixo).
                        mutatedIndividual(i) = effectiveLowerBound;
                    else
                        % Amostra um novo valor uniformemente no intervalo.
                        mutatedIndividual(i) = effectiveLowerBound + rand * (effectiveUpperBound - effectiveLowerBound);
                    end
                end
            end
            % O comentário final da sua função original sobre a eficácia da mutação uniforme é muito bom e pode ser mantido.
            % A mutação uniforme é eficaz para problemas onde é benéfico explorar o espaço
            % de busca de maneira ampla e introduzir variações significativas.
        end

        % Mutação Creep
        function mutatedIndividual = creepMutate(obj, individual, creepFactorOptional)
            % Objetivo: Introduzir pequenas mutações (perturbações aleatórias)
            %           em um indivíduo, explorando a vizinhança da solução atual.
            % individual: Um indivíduo (solução) que será potencialmente mutado.
            % creepFactorOptional: (Opcional) Fator para determinar o tamanho máximo do passo
            %                      da mutação (ex: 0.02 para 2% do range do gene).
            %                      Se não fornecido, usa obj.creepMutationFactor ou um valor padrão.
            % Utiliza obj.mutationRate e obj.paramBounds.

            if nargin < 3 || isempty(creepFactorOptional)
                if isprop(obj, 'creepMutationFactor') && ~isempty(obj.creepMutationFactor)
                    factor = obj.creepMutationFactor;
                else
                    factor = 0.02; % Fator padrão se não especificado
                end
            else
                factor = creepFactorOptional;
            end

            if ~isscalar(factor) || ~isnumeric(factor) || factor < 0
                error('GA_V2:creepMutate:invalidFactor', ...
                    'O fator para mutação Creep (creepFactor) deve ser um escalar numérico não negativo.');
            end

            if isempty(individual)
                mutatedIndividual = [];
                return;
            end

            numGenes = length(individual);
            mutatedIndividual = individual; % Copiar o indivíduo

            % Validar obj.paramBounds
            if isempty(obj.paramBounds) || size(obj.paramBounds, 1) ~= numGenes || size(obj.paramBounds, 2) ~= 2
                error('GA_V2:creepMutate:invalidParamBounds', ...
                    'obj.paramBounds não está definido corretamente ou suas dimensões não correspondem ao numGenes.');
            end

            for i = 1:numGenes
                if rand <= obj.mutationRate % Decide se este gene específico sofrerá mutação

                    originalGeneBound1 = obj.paramBounds(i, 1);
                    originalGeneBound2 = obj.paramBounds(i, 2);

                    % --- APRIMORAMENTO: Tratamento robusto de limites ---
                    effectiveLowerBound = min(originalGeneBound1, originalGeneBound2);
                    effectiveUpperBound = max(originalGeneBound1, originalGeneBound2);

                    if originalGeneBound1 > originalGeneBound2
                        warning('GA_V2:creepMutate:swappedBounds', ...
                            'Para o gene %d, os limites em obj.paramBounds ([%f, %f]) estavam invertidos. Usando [%f, %f] para mutação e clamping.', ...
                            i, originalGeneBound1, originalGeneBound2, effectiveLowerBound, effectiveUpperBound);
                    end

                    geneRange = effectiveUpperBound - effectiveLowerBound;

                    % creepStepSize é o desvio máximo da posição original do gene
                    creepStepSize = geneRange * factor;

                    % Aplicando a mutação creep:
                    % (rand() - 0.5) * 2 gera um valor aleatório em aprox. [-1, 1]
                    % Multiplicar por creepStepSize resulta em uma perturbação em [-creepStepSize, +creepStepSize]
                    perturbation = (rand() - 0.5) * 2 * creepStepSize;
                    mutatedValue = mutatedIndividual(i) + perturbation;

                    % Garantir que o valor mutado respeite os limites efetivos
                    mutatedIndividual(i) = max(min(mutatedValue, effectiveUpperBound), effectiveLowerBound);
                end
            end
            % O comentário final da sua função original sobre o ajuste do tamanho do passo é muito bom e pode ser mantido.
            % O tamanho do passo da mutação creep pode ser ajustado para controlar a magnitude da mutação. Um tamanho de passo
            % maior pode resultar em mudanças mais significativas nos valores dos genes.
        end

        function [cost] = f_motor_high_data(obj, p)
            polos_data = obj.Polos;
            J =  obj.J_inertia;
            t_coulomb_data = obj.T_coulomb; % [N.m] - Torque de atrito CONSTANTE (modelo novo e mais preciso)

            % --- Parâmetros do Motor (vetor de entrada 'p') ---
            Rs = p(1);
            Rr = p(2);
            Lm = p(3);
            Lls = p(4);
            Llr = p(4); % Llr é igual a Lls neste modelo

            % --- Verificação de robustez para evitar NaN/Inf ---
            if Lls <= 1e-7 || Lm <= 1e-7 || Rs <= 1e-7 || Rr <= 1e-7
                cost = 1e20; % Custo muito alto para parâmetros inválidos
                return;
            end

            f = obj.frequencia_amostragem;                                    
            Tsc = 1/f;                                     
            p_data = obj.p_substeps;                                        
            h = Tsc/p_data;                                   
            t_simu_data = obj.Tsimu;
            Np = t_simu_data/Tsc;
            Tnp = Np*p_data;
            % weles = 2*pi*obj.freq_reduzida;
            w_base = 2*pi*60;

            % Constantes para solução mecânica
            B1 = polos_data/(2*J);

            %% Constantes
            cB1 = h*B1;
            h_wbase = h*w_base;
            % h_weles = 0;
            
            Lml = 1/(1/Lm + 1/Lls + 1/Llr);
            Xls = w_base*Lls;
            cXls = 1/Xls;
            cTe = 0.75*polos_data*1/w_base;
            
            c1 = Lml/Lls;
            c2 = Lml/Llr;
            c7 = h*Rs/Lls;
            c8 = h*Rr/Llr;

            v_beta_data = obj.v_beta;
            v_alpha_data = obj.v_alpha;
            % Inicialização de vetores e variáveis de estado
            Fqs = 0; Fds = 0; Fqr = 0; Fdr = 0; wr = 0;

            Iqs_calc = zeros(Tnp, 1);
            Ids_calc = zeros(Tnp, 1);

            for k = 1:Np
                for ksuper=1:p_data
                    idx = p_data*(k-1) + ksuper;

                    % h_weles = h*weles(idx);
            
                    Fqm = c1*Fqs + c2*Fqr;
                    Fdm = c1*Fds + c2*Fdr;
            
                    % Fqs = Fqs + h_wbase*v_q_data(idx) - h_weles*Fds - c7*(Fqs-Fqm);
                    % Fds = Fds + h_wbase*v_d_data(idx) + h_weles*Fqs - c7*(Fds-Fdm);

                    Fqs = Fqs + h_wbase*v_beta_data(idx) - c7*(Fqs-Fqm);
                    Fds = Fds + h_wbase*v_alpha_data(idx) - c7*(Fds-Fdm);
            
                    % Fqr = Fqr + h*wr*Fdr - h_weles*Fdr + c8*(Fqm-Fqr);
                    % Fdr = Fdr + h_weles*Fqr - h*wr*Fqr + c8*(Fdm-Fdr);

                    Fqr = Fqr + h*wr*Fdr + c8*(Fqm-Fqr);
                    Fdr = Fdr - h*wr*Fqr + c8*(Fdm-Fdr);
            
                    Iqs = (Fqs-Fqm)*cXls;
                    Ids = (Fds-Fdm)*cXls;

                    Te = cTe*(Fds*Iqs - Fqs*Ids);
            
                    % Solução mecânica
            
                    wr = wr + cB1*Te - cB1*t_coulomb_data*sign(wr);

                    Iqs_calc(idx) = Iqs;
                    Ids_calc(idx) = Ids;
                end

            end % Fim do loop principal k

            % Vetores de dados reais, ajustados para o mesmo tamanho do simulado
            iqs_real = obj.i_beta(1:Tnp); 
            ids_real = obj.i_alpha(1:Tnp);
            
            % Vetores simulados
            iqs_sim = Iqs_calc; % Supondo que você salvou o vetor Iqs da simulação
            ids_sim = Ids_calc; % Supondo que você salvou o vetor Ids da simulação
            % 
            erro_iqs = iqs_real - iqs_sim;
            erro_ids = ids_real - ids_sim;

            % Custo é o RMSE do vetor de erro de corrente total
            cost_shape = sum(erro_iqs.^2 + erro_ids.^2);

            cost_w = sqrt(abs(w_base^2 - wr^2));

            % Característica 1: Valor RMS (Root Mean Square)
            % rms_iqs_real = rms(iqs_real);
            % rms_iqs_sim  = rms(iqs_sim);
            % erro_rms_iqs = abs(rms_iqs_real - rms_iqs_sim);
            % 
            % rms_ids_real = rms(ids_real);
            % rms_ids_sim  = rms(ids_sim);
            % erro_rms_ids = abs(rms_ids_real - rms_ids_sim);

            % Característica 2: Valor de Pico (Amplitude)
            % pico_iqs_real = max(abs(iqs_real));
            % pico_iqs_sim  = max(abs(iqs_sim));
            % erro_pico_iqs = abs(pico_iqs_real - pico_iqs_sim);

            % pico_ids_real = max(abs(ids_real));
            % pico_ids_sim  = max(abs(ids_sim));
            % erro_pico_ids = abs(pico_ids_real - pico_ids_sim);
            % 
            % erro_rms_total = erro_rms_iqs + erro_rms_ids;
            % erro_pico_total = erro_pico_iqs + erro_pico_ids;

            % --- ETAPA DE NORMALIZAÇÃO ---
            % Adicionamos um pequeno epsilon para evitar divisão por zero se o sinal for nulo
            epsilon = 1e-9; 

            % Normalizador para o RMSE: O RMS da corrente real total.
            norm_fator_shape = sum(iqs_real.^2 + ids_real.^2) + epsilon;

            % % Normalizador para o erro RMS: A soma dos RMS reais.
            % norm_fator_rms = rms_iqs_real + rms_ids_real + epsilon;
            % 
            % % Normalizador para o erro de Pico: A soma dos picos reais.
            % norm_fator_pico = max(abs(iqs_real)) + max(abs(ids_real)) + epsilon;

            % Aplicando a normalização para colocar todos os erros na mesma escala (aprox. 0-1)
            cost_shape_norm = cost_shape / norm_fator_shape;
            % erro_rms_norm   = erro_rms_total / norm_fator_rms;
            % erro_pico_norm  = erro_pico_total / norm_fator_pico;

            % --- CÁLCULO DO CUSTO FINAL NORMALIZADO ---
            % Agora os pesos P representam a importância real de cada objetivo
            P_shape = 1;  

            % cost = (P_shape * cost_shape_norm) + (P_rms * erro_rms_norm) + (P_pico * erro_pico_norm) + (w_base - wr)^2;
            cost = (P_shape * cost_shape_norm) + cost_w/w_base;

            % --- Verificação Final do Custo ---
            if isnan(cost) || isinf(cost) || cost < 0
                cost = 1e20;
            end
        end

    end

end