CREATE OR REPLACE FUNCTION public.f_critical(alpha double precision, d1 integer, d2 integer)
 RETURNS double precision
 LANGUAGE plpgsql
 IMMUTABLE STRICT
AS $function$
declare lo double precision := 0; hi double precision := 1; mid double precision;
begin
    if alpha <= 0 or alpha >= 1 then raise exception 'alpha must be between 0 and 1, got %', alpha; end if;
    while public.f_sf(hi, d1, d2) > alpha and hi < 1e15 loop hi := hi * 2; end loop;
    for i in 1..200 loop
        mid := (lo + hi) / 2;
        if public.f_sf(mid, d1, d2) > alpha then lo := mid; else hi := mid; end if;
        exit when hi - lo < 1e-12 * greatest(1, hi);
    end loop;
    return (lo + hi) / 2;
end
$function$
;
