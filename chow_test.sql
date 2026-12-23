CREATE OR REPLACE FUNCTION public.chow_test(y numeric[], x numeric[], is_after boolean[], alpha numeric DEFAULT 0.05)
 RETURNS TABLE(n_before integer, n_after integer, n_params integer, coef_before double precision[], coef_after double precision[], rss_pooled double precision, rss_before double precision, rss_after double precision, f_statistic numeric, df1 integer, df2 integer, critical_value numeric, p_value double precision, significant boolean, conclusion text)
 LANGUAGE plpgsql
 STABLE
AS $function$
declare
    nd integer := array_ndims(x); k_x integer; len integer := array_length(y, 1);
    y_all double precision[]; x_all double precision[];
    y_b double precision[]; x_b double precision[]; y_a double precision[]; x_a double precision[];
    cnt_b integer; cnt_a integer; p integer;
    c_b double precision[]; c_a double precision[];
    r_p double precision; r_b double precision; r_a double precision; r_s double precision;
    f double precision; d1 integer; d2 integer; pv double precision; crit double precision;
    var_b double precision; var_a double precision;
begin
    if nd not in (1, 2) then raise exception 'x must be a 1-D array (one regressor) or 2-D array (one row per observation)'; end if;
    if array_length(x, 1) <> len or array_length(is_after, 1) <> len then
        raise exception 'y, x and is_after must have the same number of rows, got %, %, %',
            len, array_length(x, 1), array_length(is_after, 1);
    end if;
    k_x := case when nd = 1 then 1 else array_length(x, 2) end;

    -- Observations with a null anywhere are dropped.
    with obs as (
        select i, y[i]::double precision yi, is_after[i] af,
               case when nd = 1 then array[x[i]::double precision]
                    else array(select x[i][j]::double precision from generate_series(1, k_x) j order by j) end xi
        from generate_series(1, len) i
    ), ok as (
        select * from obs where yi is not null and af is not null and array_position(xi, null) is null
    )
    select array_agg(yi order by i), array_agg(xi order by i),
           array_agg(yi order by i) filter (where not af), array_agg(xi order by i) filter (where not af),
           array_agg(yi order by i) filter (where af), array_agg(xi order by i) filter (where af),
           count(*) filter (where not af), count(*) filter (where af)
      into y_all, x_all, y_b, x_b, y_a, x_a, cnt_b, cnt_a
      from ok;

    p := k_x + 1;
    if cnt_b <= p or cnt_a <= p then
        raise exception 'Each period needs more observations than parameters (%), got % before and % after', p, cnt_b, cnt_a;
    end if;

    select o.rss into r_p from public.ols_fit(y_all, x_all) o;
    select o.coef, o.rss into c_b, r_b from public.ols_fit(y_b, x_b) o;
    select o.coef, o.rss into c_a, r_a from public.ols_fit(y_a, x_a) o;
    r_s := r_b + r_a;

    if r_s = 0 then raise exception 'Both periods fit perfectly, so the F statistic is undefined'; end if;

    d1 := p;
    d2 := cnt_b + cnt_a - 2 * p;
    f := greatest(0.0, ((r_p - r_s) / d1) / (r_s / d2));
    pv := public.f_sf(f, d1, d2);
    crit := public.f_critical(alpha::double precision, d1, d2);

    if least(cnt_b, cnt_a) < 20 then
        raise notice 'Smallest period has only % observations; treat the p-value as indicative.', least(cnt_b, cnt_a);
    end if;
    var_b := r_b / (cnt_b - p); var_a := r_a / (cnt_a - p);
    if greatest(var_b, var_a) >= 4 * least(var_b, var_a) then
        raise notice 'Residual variance differs by more than 4:1 between periods (% vs %). Chow assumes equal variance, so the p-value is unreliable here.',
            round(var_b::numeric, 6), round(var_a::numeric, 6);
    end if;

    return query select cnt_b, cnt_a, p, c_b, c_a, r_p, r_b, r_a,
        round(f::numeric, 4), d1, d2, round(crit::numeric, 4), pv, pv < alpha,
        case when pv < alpha
             then 'Reject the null hypothesis: the regression relationship changed between the two periods.'
             else 'Fail to reject the null hypothesis: no significant change in the relationship between the two periods.' end;
end
$function$
;
