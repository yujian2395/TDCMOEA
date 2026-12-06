function [groups, details] = ConstraintGrouping(Population, overlapThreshold)
    if nargin < 2 || isempty(overlapThreshold)
        overlapThreshold = 0.15;
    end
    if isnumeric(Population)
        cons = Population;
    else
        cons = vertcat(Population.cons);
    end
    [N, nCon] = size(cons);
    V = cons > 0;
    sim = zeros(nCon);
    for i = 1:nCon
        sim(i,i) = double(any(V(:,i)));

        for j = i+1:nCon
            unionCount = nnz(V(:,i) | V(:,j));

            if unionCount > 0
                sim(i,j) = nnz(V(:,i) & V(:,j)) / unionCount;
                sim(j,i) = sim(i,j);
            end
        end
    end
    vio = max(0,cons);
    scale = max(vio,[],1);
    scale(scale == 0) = 1;
    normalized = vio ./ scale;
    groups = num2cell(1:nCon);
    link = sim;
    while numel(groups) > 1
        scores = triu(link,1);
        [best,index] = max(scores(:));
        if best <= 0 || best < overlapThreshold
            break;
        end
        [i,j] = ind2sub(size(scores),index);
        groups{i} = sort([groups{i},groups{j}]);
        link(i,:) = min(link(i,:),link(j,:));
        link(:,i) = link(i,:).';
        link(j,:) = [];
        link(:,j) = [];
        groups(j) = [];
    end
    rate = zeros(1,nCon);
    if N > 0
        rate = mean(V,1);
    end
    [groups, groupDetails] = rankGroups( ...
        groups,V,normalized);
    for i = 1:numel(groups)
        c = groups{i}(:);
        [~,order] = sortrows([-reshape(rate(c),[],1),c]);
        groups{i} = reshape(c(order),1,[]);
    end
    details = groupDetails;
    details.Similarity = sim;
    details.ViolationRate = rate;
    details.Threshold = overlapThreshold;
    details.InitialSampleSize = N;
end

function [sorted, details] = rankGroups(groups,V,normalized)
    G = numel(groups);
    impact = zeros(G,1);
    severity = zeros(G,1);
    member = zeros(G,1);
    for g = 1:G
        c = groups{g};
        others = setdiff(1:size(V,2),c);
        impact(g) = mean( ...
            any(V(:,c),2) & ~any(V(:,others),2));
        severity(g) = mean(mean(normalized(:,c),2));
        member(g) = min(c);
    end
    priority = 0.5 * impact / max([impact;eps]) +  0.5 * severity / max([severity;eps]);
    [~,order] = sortrows([-priority,member]);
    sorted = groups(order);
    details = struct();
    details.Impact = impact(order);
    details.Severity = severity(order);
    details.Priority = priority(order);

end
