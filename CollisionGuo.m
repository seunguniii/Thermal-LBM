function Fpost = CollisionGuo(omega, F, Feq, V, Fx, Fy, ex, ey, w, cs2, active)

[row, col, q] = size(F);

Fpost = zeros(size(F), 'like', F);

Vx = V(:,:,1);
Vy = V(:,:,2);

pref = 1 - 0.5*omega;

for j = 1:q

    cx = ex(1,1,j);
    cy = ey(1,1,j);

    eu = cx.*Vx + cy.*Vy;

    A = (cx-Vx)./cs2 + eu.*cx./(cs2^2);
    B = (cy-Vy)./cs2 + eu.*cy./(cs2^2);

    source = w(j)*pref.*(A.*Fx + B.*Fy);

    f = F(:,:,j);
    feq = Feq(:,:,j);

    fpost = f - omega*(f-feq) + source;

    fpost(~active) = 0;

    Fpost(:,:,j) = fpost;
end

end