function G = ThermalEquilibrium(T, V, eT, wT, csT2)
q = numel(wT);
wi = reshape(wT, 1, 1, q);

exT = reshape(eT(:, 1), 1, 1, q);
eyT = reshape(eT(:, 2), 1, 1, q);

Vx = V(:, :, 1);
Vy = V(:, :, 2);

eV = Vx.*exT + Vy.*eyT;

G = wi.*T.*(1 + eV./csT2);
end