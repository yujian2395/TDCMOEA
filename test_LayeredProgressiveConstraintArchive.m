function test_LayeredProgressiveConstraintArchive()
    testInactiveConstraintIndependence();
    testIndexAlignmentAfterFiltering();
    testEmptyActiveSetAndFallback();
    fprintf('LPCA regression tests passed.\n');
end

function testInactiveConstraintIndependence()
    pop = [candidate(20, [2, 2], [0, 0]), ...
           candidate(10, [1, 1], [0, 100])];
    a = LayeredProgressiveConstraintArchive(pop(1), pop(2), 1, 1);
    pop(1).cons(2) = 200;
    pop(2).cons(2) = 0;
    b = LayeredProgressiveConstraintArchive(pop(1), pop(2), ...
                                             [true, false], 1, pop(1), 1, 10);
    assert(isequal([a.decs], 10) && isequal([b.decs], 10), ...
           'Changing an inactive constraint changed the selected individual.');
    assert(isequal(a.cons, [0, 100]), ...
           'The returned individual must keep its original full constraint vector.');
    pop(2).cons(2) = NaN;
    c = LayeredProgressiveConstraintArchive(pop(1), pop(2), 1, 1);
    assert(isequal([c.decs], 10) && isnan(c.cons(2)), ...
           'An inactive constraint was used for validity filtering.');
end

function testIndexAlignmentAfterFiltering()
    left = candidate(11, [0, 4], [0, 12]);
    right = candidate(22, [4, 0], [0, 40]);
    middle = candidate(33, [2, 2], [0, 33]);
    worse = candidate(44, [5, 5], [0, 0]);
    rejected = [candidate(90, [-5, -5], [1, 0]), ...
                candidate(91, [-4, -4], [2, 0])];

    baseline = LayeredProgressiveConstraintArchive([left, right], middle, 1, 2);
    archive = [rejected(1), left, rejected(2)];
    offspring = [right, middle, worse];
    actual = LayeredProgressiveConstraintArchive(archive, offspring, 1, 2);
    ids = [actual.decs];
    assert(numel(ids) == 2 && numel(unique(ids)) == 2, ...
           'Truncation must choose two distinct candidates.');
    assert(ids(1) == 33 && isequal(ids, [baseline.decs]), ...
           'Filtered rows shifted the identity of the selected candidates.');
    assert(isequal(actual(1).objs, middle.objs) && ...
           isequal(actual(1).cons, middle.cons), ...
           'The selected individual is not the original source row.');
end

function testEmptyActiveSetAndFallback()
    pop = [candidate(1, [2, 2], [2, 0]), ...
           candidate(2, [1, 1], [5, 0])];
    unconstrained = LayeredProgressiveConstraintArchive(pop, pop([]), [], 2);
    fallback = LayeredProgressiveConstraintArchive(pop, pop([]), 1, 2);
    assert(isequal([unconstrained.decs], [2, 2]), ...
           'An empty active set must select using objectives only.');
    assert(isequal([fallback.decs], [1, 1]), ...
           'With no active-feasible solution, fallback must use minimum active CV.');
end

function item = candidate(id, obj, con)
    item = struct('decs', id, 'objs', obj, 'cons', con);
end
