function passes = find_passes(t0, t1, cfg)
dt = cfg.pass.dt_scan;
t  = t0:dt:t1;
ok = false(size(t));
for k = 1:numel(t), ok(k) = pass_flags(t(k), cfg); end
d     = diff([false, ok, false]);
i_on  = find(d == 1);              % first sample inside each pass
i_off = find(d == -1) - 1;         % last sample inside each pass
passes = struct('t_start', {}, 't_end', {}, 'el_max', {}, 't_el_max', {}, 'sun_el', {});
for p = 1:numel(i_on)
    ts = refine_edge(t(i_on(p)) - dt, t(i_on(p)), cfg);
    te = refine_edge(t(i_off(p)) + dt, t(i_off(p)), cfg);
    tt = ts:1:te;
    el = zeros(size(tt)); se = el;
    for k = 1:numel(tt), [~, el(k), se(k)] = pass_flags(tt(k), cfg); end
    [elmax, kmax] = max(el);
    passes(end+1) = struct('t_start', ts, 't_end', te, 'el_max', elmax, ...
                           't_el_max', tt(kmax), 'sun_el', se(kmax));
end
end

function t_edge = refine_edge(t_out, t_in, cfg)
for k = 1:20                       % 20 halvings of 20 s is about 2e-5 s
    tm = 0.5*(t_out + t_in);
    if pass_flags(tm, cfg), t_in = tm; else, t_out = tm; end
end
t_edge = t_in;
end