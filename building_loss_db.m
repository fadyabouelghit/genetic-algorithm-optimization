function L = building_loss_db()
% BUILDING_LOSS_DB  Loss in dB taken off every received signal (macros and FBSs).
%
%   Returns 0 when the loss is off and loss_db when it is on. The setting is in
%   building_loss.json, which the Python scripts read too. To switch the loss for
%   one session only, without editing the file:
%       setenv('GA_BUILDING_LOSS', 'on')    or 'off'; '' goes back to the file
%
%   The loss is applied when signals are read, never stored in the saved power
%   maps, so the same maps serve both cases. Noise is not changed.
    cfg = jsondecode(fileread(fullfile(fileparts(mfilename('fullpath')), 'building_loss.json')));
    enabled = logical(cfg.enabled);
    override = lower(strtrim(getenv('GA_BUILDING_LOSS')));
    if ~isempty(override)
        assert(any(strcmp(override, {'on', 'off'})), ...
            'GA_BUILDING_LOSS must be "on" or "off", got "%s".', override);
        enabled = strcmp(override, 'on');
    end
    L = double(enabled) * double(cfg.loss_db);
end
