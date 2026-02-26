function F = F(p, p1, rho1, p2, rho2)
    F = ff(p, p1, rho1) + ff(p, p2, rho2);
end