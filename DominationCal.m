function NonDominated = DominationCal(Population, Add, R)
    NonDominated = false(1,0);
    if isempty(Population), return; end
    Obj = vertcat(Population.objs);
    N = size(Obj,1);
    CV = zeros(N,1);
    if Add == 1
        Con = vertcat(Population.cons);
        if ~isempty(Con), CV = sum(max(0,Con),2); end
    end
    Key = [Obj,CV];
    if ~isstruct(Population) || isfield(Population,'decs')
        Key = [Key,vertcat(Population.decs)];
    end
    [Key,originalRows] = sortrows(Key);
    Obj = Obj(originalRows,:);
    CV = CV(originalRows);
    feasible = CV <= 0;
    dominated = false(N,1);
    for i = 1:N-1
        equalObj = all(Obj(i,:) == Obj,2);
        rightBetter = all(Obj <= Obj(i,:),2);
        leftBetter = all(Obj(i,:) <= Obj,2);
        for j = i+1:N
            if equalObj(j)
                if CV(i) < CV(j) || (Add == 0 && any(Key(i,:) ~= Key(j,:)))
                    dominated(j) = true;
                elseif CV(i) > CV(j)
                    dominated(i) = true;
                end
            elseif rightBetter(j) && (feasible(j) || CV(j) <= CV(i))
                dominated(i) = true;
            elseif leftBetter(j) && (feasible(i) || CV(i) <= CV(j))
                dominated(j) = true;
            end
        end
    end
    candidates = find(~dominated);
    if R > 0 && numel(candidates) > 1
        lower = min(Obj,[],1);
        span = max(Obj,[],1)-lower;
        Z = zeros(size(Obj));
        varying = span > 0;
        Z(:,varying) = (Obj(:,varying)-lower(varying))./span(varying);
        distance = pdist2(Z,Z);
        sameStatus = feasible == feasible.';
        overlap = R/1000;
        countThreshold = 15;

        for a = 1:numel(candidates)-1
            i = candidates(a);
            for b = a+1:numel(candidates)
                if dominated(i), break; end
                j = candidates(b);
                if dominated(j) || ~sameStatus(i,j), continue; end
                dij = distance(i,j);
                if dij > R, continue; end
                if dij <= overlap
                    if CV(j) < CV(i)
                        dominated(i) = true;
                    elseif any(Key(i,:) ~= Key(j,:))
                        dominated(j) = true;
                    end
                    continue;
                end

                di = distance(i,:);
                dj = distance(j,:);
                neighborsI = di > 0 & di <= dij/2 & sameStatus(i,:);
                neighborsJ = dj > 0 & dj <= dij/2 & sameStatus(j,:);
                countI = nnz(neighborsI);
                countJ = nnz(neighborsJ);

                if countI == 0 && countJ == 0
                    continue; 
                elseif countI == 0 || countJ-countI >= countThreshold
                    dominated(j) = true;
                elseif countJ == 0 || countI-countJ >= countThreshold
                    dominated(i) = true;
                else
                    gap = mean(di(neighborsI))-mean(dj(neighborsJ));
                    if gap > dij/5
                        dominated(j) = true;
                    elseif gap < -dij/5
                        dominated(i) = true;
                    end
                end
            end
        end
    end

    NonDominated = false(1,N);
    NonDominated(originalRows) = ~dominated;
end
