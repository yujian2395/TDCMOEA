function LPCA = LayeredProgressiveConstraintArchive(LPCA, Offspring, activeCons, N)
    All = [LPCA, Offspring];
    if isempty(All) || N <= 0
        LPCA = All([]);
        return;
    end
    Obj = vertcat(All.objs);
    Cons = vertcat(All.cons);
    if isempty(Cons)
        Cons = zeros(size(Obj, 1), 0);
    end
    ActiveCons = Cons(:, unique(activeCons(:)));
    activeCV = sum(max(0, ActiveCons), 2);
    validRows = find(all(isfinite(Obj), 2) & ...
                     all(isfinite(ActiveCons), 2) & isfinite(activeCV));
    if isempty(validRows)
        LPCA = All([]);
        return;
    end
    rows = validRows(activeCV(validRows) <= 0);
    if isempty(rows)
        [~, best] = min(activeCV(validRows));
        rows = validRows(best);
    else
        activePopulation = struct('objs', Obj(rows, :), ...
                                  'decs', vertcat(All(rows).decs), ...
                                  'cons', ActiveCons(rows, :));
        nonDominated = DominationCal(activePopulation, 1, 1e-3);
        if any(nonDominated(:))
            rows = rows(nonDominated(:));
        else
            rows = rows(1);
        end
    end

    P = numel(rows);
    if P <= N
        positions = mod(0:N-1, P) + 1;
    else
        positions = selectByDirection(Obj(rows, :), N);
    end
    LPCA = All(reshape(rows(positions), 1, []));
end

function positions = selectByDirection(Obj, N)
    [P, M] = size(Obj);
    diagonal = ones(1, M) / sqrt(M);
    if N == 1 || M == 1
        W = diagonal;
    else
        W = UniformPoint(N, M);
        W(1, :) = diagonal;
        W = W(1:min(size(W, 1), N), :);
    end
    W = W ./ sqrt(sum(W.^2, 2));

    lower = min(Obj, [], 1);
    span = max(Obj, [], 1) - lower;
    span(span == 0) = 1;
    directions = (Obj - lower) ./ span;
    lengthByRow = sqrt(sum(directions.^2, 2));
    zeroRows = lengthByRow == 0;
    directions(zeroRows, :) = repmat(diagonal, nnz(zeroRows), 1);
    lengthByRow(zeroRows) = 1;
    directions = directions ./ lengthByRow;
    similarity = W * directions.';
    positions = zeros(1, N);
    available = true(1, P);
    for i = 1:N
        direction = 1 + mod(i - 1, size(W, 1));
        score = similarity(direction, :);
        score(~available) = -Inf;
        [~, positions(i)] = max(score);
        available(positions(i)) = false;
    end
end
