function test_DominationCal()
    testBothCandidatesHaveNoNeighbors();
    testCallerRadiusControlsPruning();
    testObjectiveRescalingInvariance();
    fprintf('DominationCal regression tests passed (3 cases).\n');
end

function testBothCandidatesHaveNoNeighbors()
    population = [makeSolution(1,[0,1]), makeSolution(2,[1,0])];
    % sqrt(2) < R, but neither point has a neighbor within sqrt(2)/2.
    expected = [1,2];
    assert(isequal(retainedIDs(population,1.5), expected), ...
        'Both isolated candidates must survive the density comparison.');
    assert(isequal(retainedIDs(population([2,1]),1.5), expected), ...
        'Reversing two isolated candidates changed the retained IDs.');
end

function testCallerRadiusControlsPruning()
    population = [makeSolution(1,[0,1]), ...
                  makeSolution(2,[0.01,0.99]), ...
                  makeSolution(3,[0.011,0.989]), ...
                  makeSolution(4,[1,0])];
    assert(isequal(retainedIDs(population,0), [1,2,3,4]), ...
        'R = 0 must disable density pruning for this nondominated set.');

    expected = [1,4];
    assert(isequal(retainedIDs(population,0.02), expected), ...
        'At R = 0.02, the two candidates near solution 1 must be pruned.');
    assert(isequal(retainedIDs(population([3,4,1,2]),0.02), expected), ...
        'Reordering the four candidates changed the retained IDs.');
end

function ids = retainedIDs(population, radius)
    keep = DominationCal(population,1,radius);
    ids = sort([population(keep).decs]);
end

function solution = makeSolution(id, objectives)
    solution = struct('decs',id,'objs',objectives,'cons',0);
end

function testObjectiveRescalingInvariance()
    population = [makeSolution(1,[0,1]), ...
                  makeSolution(2,[0.01,0.99]), ...
                  makeSolution(3,[0.011,0.989]), ...
                  makeSolution(4,[1,0])];

    scaledPopulation = population;
    for i = 1:numel(scaledPopulation)
        scaledPopulation(i).objs(1) = ...
            100 * scaledPopulation(i).objs(1);
    end

    R = 0.02;
    originalIDs = retainedIDs(population,R);
    scaledIDs = retainedIDs(scaledPopulation,R);

    assert(isequal(originalIDs,[1,4]), ...
        'The original population must retain candidates 1 and 4.');
    assert(isequal(scaledIDs,originalIDs), ...
        'Rescaling the first objective changed the retained candidate IDs.');
end
