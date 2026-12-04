function [q_R, w_R, wdot_R] = ref_attitude(t, cfg)
%REF_ATTITUDE Mission pointing reference, chosen by cfg.ref.type.
%   'lvlh'      nadir pointing (default if cfg.ref is absent)
%   'sun_hold'  inertial hold with the mirror normal at a set angle to the Sun
%   Add new reference types here (e.g. the mirror's Sun-target bisector).
wdot_R = zeros(3,1);
if ~isfield(cfg, 'ref') || strcmp(cfg.ref.type, 'lvlh')
    [q_R, w_R] = lvlh_ref(t, cfg);
else
    switch cfg.ref.type
        case 'sun_hold'
            [q_R, w_R] = sun_hold_ref(t, cfg);
        case 'track'
            [q_R, w_R, wdot_R] = track_ref(t, cfg);
        case 'acquire'
            [q_R, w_R, wdot_R] = acquire_ref(t, cfg);
        
        otherwise
            error('Unknown reference type: %s', cfg.ref.type);
    end
end
end