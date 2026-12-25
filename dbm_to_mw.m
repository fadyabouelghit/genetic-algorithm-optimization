function mw = dbm_to_mw(dbm)
% DBM_TO_MW  Convert transmit power from dBm to milliwatts.
%   Transmit powers are stored in dBm everywhere (QuaDRiGa reads tx_power as
%   dBm). dBm values must never be summed directly: convert first, then add.
%   A station that is off contributes 0 mW, so mask it before or after this
%   call. dbm_to_mw(0) is 1 mW, not 0.
    mw = 10 .^ (dbm / 10);
end
