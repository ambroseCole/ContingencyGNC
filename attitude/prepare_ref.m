function cfg = prepare_ref(t_a, t_b, t_ref, cfg)
%PREPARE_REF Build what the tracking reference needs over [t_a, t_b] before sampling.
%   For the no-spin roll convention (the default), this is the transport table
%   (NOSPIN_TABLE), anchored to the plane-of-incidence frame at t_ref (normally
%   the pass start). A margin covers the finite-difference stencils.
conv = 'nospin';
if isfield(cfg.ref, 'roll_conv'), conv = cfg.ref.roll_conv; end
if strcmp(conv, 'nospin')
    m = 5 * cfg.ref.h_fd + 2;
    cfg.ref.nospin = nospin_table(t_a - m, t_b + m, t_ref, cfg, 1);
end
end