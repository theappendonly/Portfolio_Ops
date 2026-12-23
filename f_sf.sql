CREATE OR REPLACE FUNCTION public.f_sf(f double precision, d1 integer, d2 integer)
 RETURNS double precision
 LANGUAGE plpgsql
 IMMUTABLE STRICT
AS $function$
-- Upper tail of the F distribution, through the regularized incomplete beta function.
declare
    x double precision; a double precision; b double precision; lead double precision;
    flip boolean; xx double precision; aa double precision; bb double precision;
    qab double precision; qap double precision; qam double precision;
    c double precision := 1.0; d double precision; h double precision; m2 integer;
    t double precision; del double precision; cf double precision;
    eps constant double precision := 1e-15; fpmin constant double precision := 1e-300;
begin
    if d1 < 1 or d2 < 1 then raise exception 'Degrees of freedom must be positive, got % and %', d1, d2; end if;
    if f <= 0 then return 1.0; end if;
    x := d2 / (d2 + d1 * f);
    a := d2 / 2.0; b := d1 / 2.0;
    if x <= 0 then return 0.0; end if;
    if x >= 1 then return 1.0; end if;
    lead := public.ln_gamma(a + b) - public.ln_gamma(a) - public.ln_gamma(b)
            + a * ln(x) + b * ln(1 - x);
    flip := x >= (a + 1) / (a + b + 2);
    if flip then xx := 1 - x; aa := b; bb := a; else xx := x; aa := a; bb := b; end if;
    -- Lentz continued fraction
    qab := aa + bb; qap := aa + 1; qam := aa - 1;
    d := 1 - qab * xx / qap; if abs(d) < fpmin then d := fpmin; end if;
    d := 1 / d; h := d;
    for m in 1..10000 loop
        m2 := 2 * m;
        t := m * (bb - m) * xx / ((qam + m2) * (aa + m2));
        d := 1 + t * d; if abs(d) < fpmin then d := fpmin; end if;
        c := 1 + t / c; if abs(c) < fpmin then c := fpmin; end if;
        d := 1 / d; h := h * d * c;
        t := -(aa + m) * (qab + m) * xx / ((aa + m2) * (qap + m2));
        d := 1 + t * d; if abs(d) < fpmin then d := fpmin; end if;
        c := 1 + t / c; if abs(c) < fpmin then c := fpmin; end if;
        d := 1 / d; del := d * c; h := h * del;
        exit when abs(del - 1) < eps;
    end loop;
    cf := h / aa;
    if flip then
        if lead < -700 then return 1.0; end if;
        return greatest(0.0, 1.0 - exp(lead) * cf);
    else
        if lead + ln(cf) < -700 then return 0.0; end if;   -- below double precision range
        return least(1.0, exp(lead) * cf);
    end if;
end
$function$
;
