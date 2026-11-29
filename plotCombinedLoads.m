function plotCombinedLoads(sweep, kIsolator, isolatorName, config)
k = sweep.n*kIsolator;
qsZ = -config.m*config.qsAxialGs*config.g/k;
qsForce = -k*qsZ;
harmZ = sweep.maxZ;
harmForce = config.m*sweep.peakAccelG*config.g;
maxZ = qsZ + sign(qsZ)*harmZ;
maxForce = qsForce + sign(qsForce)*harmForce;
qsNames = compose('%+g g', config.qsAxialGs);
x = 1:numel(qsZ);

figure(3);
theme("light");
tiledlayout(2,1);
title('Maximum Quasi-Static + Harmonic Loads');

nexttile;
bar(x, maxZ);
yline([-config.maxDeflection config.maxDeflection], 'r--', 'Limit', 'Layer', 'bottom');
xticklabels(qsNames);
ylabel('z (in)');
title('Maximum Spring Deflection');
grid on;

nexttile;
bar(x, maxForce);
xticklabels(qsNames);
ylabel('Force (lbf)');
title('Maximum Payload Force');
grid on;
end

