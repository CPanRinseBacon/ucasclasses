function result = ff(p, pi, rhoi)
    gamma = 1.4;
    ci = gamma * pi / rhoi;

    if p > pi
        term1 = (gamma + 1) * p / (2 * gamma * pi);
        term2 = (gamma - 1) / (2 * gamma);
        denominator = sqrt(term1 + term2);
        result = (p - pi) / (rhoi * ci * denominator);
    else
        exponent = (gamma - 1) / (2 * gamma);
        result = 2 * ci / (gamma - 1) * ((p / pi)^exponent - 1);
    end
end