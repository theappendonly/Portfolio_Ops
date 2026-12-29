-- DROP FUNCTION public.ols_fit(_float8, _float8);

CREATE OR REPLACE FUNCTION public.ols_fit(y double precision[], x double precision[])
 RETURNS TABLE(n_obs integer, n_params integer, coef double precision[], coef_se double precision[], rss double precision)
 LANGUAGE plpgsql
 IMMUTABLE STRICT
AS $function$
-- Ordinary least squares with an intercept added. x is 2-D: one row per observation,
-- one column per regressor, no intercept column. coef[1] is the intercept.
-- Columns are centered and scaled before solving, which keeps the normal equations
-- well conditioned, and rss is measured from actual residuals.
declare
    n integer := array_length(y, 1); k integer; p integer;
    mx double precision[]; sx double precision[]; my double precision := 0;
    m double precision[]; b double precision[]; out_coef double precision[]; out_se double precision[];
    piv integer; best double precision; tmp double precision; f double precision; w integer;
    e double precision; s double precision := 0; intercept double precision;
    sigma2 double precision; v_int double precision;
begin
    if array_ndims(x) <> 2 then raise exception 'x must be a 2-D array, one row per observation'; end if;
    if array_length(x, 1) <> n then raise exception 'y has % rows but x has %', n, array_length(x, 1); end if;
    k := array_length(x, 2); p := k + 1;
    if n <= p then raise exception 'Need more observations than parameters, got % and %', n, p; end if;

    mx := array_fill(0::double precision, array[k]);
    sx := array_fill(0::double precision, array[k]);
    for i in 1..n loop
        my := my + y[i];
        for j in 1..k loop mx[j] := mx[j] + x[i][j]; end loop;
    end loop;
    my := my / n;
    for j in 1..k loop mx[j] := mx[j] / n; end loop;
    for i in 1..n loop
        for j in 1..k loop sx[j] := sx[j] + (x[i][j] - mx[j]) ^ 2; end loop;
    end loop;
    for j in 1..k loop
        sx[j] := sqrt(sx[j]);
        if sx[j] = 0 then raise exception 'Regressor % does not vary, so its slope cannot be estimated', j; end if;
    end loop;

    -- Correlation matrix, then the regressor-y cross-products, then an identity block
    -- that turns into the inverse (needed for standard errors).
    w := 2 * k + 1;
    m := array_fill(0::double precision, array[k, w]);
    for j in 1..k loop m[j][p + j] := 1; end loop;
    for i in 1..n loop
        for j in 1..k loop
            tmp := (x[i][j] - mx[j]) / sx[j];
            for l in j..k loop m[j][l] := m[j][l] + tmp * (x[i][l] - mx[l]) / sx[l]; end loop;
            m[j][p] := m[j][p] + tmp * (y[i] - my);
        end loop;
    end loop;
    for j in 2..k loop for l in 1..j-1 loop m[j][l] := m[l][j]; end loop; end loop;

    -- Gauss-Jordan elimination with partial pivoting
    for c in 1..k loop
        piv := c; best := abs(m[c][c]);
        for r in c+1..k loop
            if abs(m[r][c]) > best then best := abs(m[r][c]); piv := r; end if;
        end loop;
        if best < 1e-10 then raise exception 'Regressors are perfectly collinear'; end if;
        if piv <> c then
            for l in 1..w loop tmp := m[c][l]; m[c][l] := m[piv][l]; m[piv][l] := tmp; end loop;
        end if;
        tmp := m[c][c];
        for l in 1..w loop m[c][l] := m[c][l] / tmp; end loop;
        for r in 1..k loop
            if r <> c then
                f := m[r][c];
                if f <> 0 then for l in 1..w loop m[r][l] := m[r][l] - f * m[c][l]; end loop; end if;
            end if;
        end loop;
    end loop;

    b := array_fill(0::double precision, array[k]);
    for j in 1..k loop b[j] := m[j][p]; end loop;

    intercept := my;
    out_coef := array_fill(0::double precision, array[p]);
    for j in 1..k loop
        b[j] := b[j] / sx[j];
        out_coef[j + 1] := b[j];
        intercept := intercept - b[j] * mx[j];
    end loop;
    out_coef[1] := intercept;

    for i in 1..n loop
        e := y[i] - my;
        for j in 1..k loop e := e - b[j] * (x[i][j] - mx[j]); end loop;
        s := s + e * e;
    end loop;

    -- Standard errors: var(b) = sigma^2 * D * inverse * D, where D undoes the scaling
    sigma2 := s / (n - p);
    out_se := array_fill(0::double precision, array[p]);
    v_int := 1.0 / n;
    for j in 1..k loop
        out_se[j + 1] := sqrt(sigma2 * m[j][p + j]) / sx[j];
        for l in 1..k loop
            v_int := v_int + mx[j] * mx[l] * m[j][p + l] / (sx[j] * sx[l]);
        end loop;
    end loop;
    out_se[1] := sqrt(sigma2 * v_int);

    return query select n, p, out_coef, out_se, s;
end
$function$
;
