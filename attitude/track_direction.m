function [n_I, d_I] = track_direction(t, cfg)
switch cfg.ref.rule
    case 'bisector'                       % reflector: normal halfway between Sun and target
        [r, ~] = orbit_circular(t, cfg);
        rT     = target_eci(t, cfg);
        [s, ~] = sun_vector(t, cfg);
        tgt    = (rT - r) / norm(rT - r);
        n_I    = (s + tgt) / norm(s + tgt);
        d_I    = s;
    otherwise
        error('Unknown tracking rule: %s', cfg.ref.rule);
end
end