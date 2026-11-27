function newF = Collision(omega, F, Feq)
v = 1 - omega;
newF = v*F + omega*Feq;
end