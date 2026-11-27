function F = FEquilibrium(c, ex, ey, w, V, Rho)
q = numel(w);

invC2 = 1/(c*c);
invC4 = invC2^2;

wi = reshape(w, 1, 1, q);

Vx = V(:,:,1);
Vy = V(:,:,2);

eV = Vx.*ex + Vy.*ey;
V2 = Vx.^2 + Vy.^2;

F = wi.*Rho.*(1 + invC2.*eV + 0.5.*invC4.*eV.^2 - 0.5.*invC2.*V2 );
end