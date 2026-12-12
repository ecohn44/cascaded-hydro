function gurobiClusterTest()
% Check that MATLAB can find Gurobi and solve a one-variable model.
gurobiPath = which('gurobi');
assert(~isempty(gurobiPath), 'Gurobi is missing from the MATLAB path.');
fprintf('Gurobi found at %s\n', gurobiPath);

model.A = sparse(1);
model.obj = 1;
model.rhs = 1;
model.sense = '<';
model.modelsense = 'max';

result = gurobi(model, struct('OutputFlag', 0));
assert(strcmp(result.status, 'OPTIMAL'), 'Gurobi returned %s.', result.status);
assert(abs(result.objval - 1) < 1e-8, 'Unexpected objective value.');
fprintf('PASS: Gurobi solved the test model (objective = 1).\n');
end
