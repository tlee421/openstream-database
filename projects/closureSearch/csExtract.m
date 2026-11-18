function rec = csExtract(rec, s, seg1, entry, mode)
%CSEXTRACT Pull the compared quantities and diagnostics from a solved case.
%   Uses the same definitions as the Obstruction plotting methods:
%     pre-obstruction film:  end of segment 1, obstructed wall
%     wake quantities:       segment 3, wake track (obstructed wall + 1)
%     z reference:           obstruction center (midpoint of axialBounds)
%   Each block is wrapped separately so one failure does not hide the rest.
%   Failures are appended to rec.message and set rec.status = "error".

w = entry.obsWall;

% --- pre-obstruction segment
try
    film = seg1.film(end);
    drop = seg1.drop(end);
    th   = film.THICK;    rec.FTpre   = th(end, w);
    wl   = film.WL;       rec.WLpre   = wl(end, w);
    u    = film.U;        rec.Upre    = u(end, w);
    liqW = film.mix.liquid.W;
    rec.Epre = drop.W(end) / liqW(end);
    tw   = film.mix.TAUW; rec.TAUWpre = tw(end, min(w, size(tw, 2)));
    zc   = (s.axialBounds(2) + s.axialBounds(3)) / 2;                  % obstruction center
    rec.zPre     = seg1.Z(:) - zc;
    rec.thickPre = th(:, w);
catch err
    rec = addError(rec, "pre-obstruction", err);
end

% Diagnostics only: a failure here is noted but does not fail the run.
% (e.g. FVAPOR errors with VAPORFRIC = CONSTANT in the current solver.)
try
    ti   = film.FVAPOR;   rec.TAUIpre = ti(end, w);
    thHH = film.THICKHH;  rec.FTpreHH = thHH(end, w);
    rec.thickPreHH = thHH(:, w);
catch err
    rec.message = strtrim(rec.message + " [diagnostic, not fatal] " + string(err.message));
end

if mode == "upstream"
    return
end

% --- wake segment
try
    seg3  = s.solutionSets(3).solver;
    film3 = seg3.film(end);
    zc    = (s.axialBounds(2) + s.axialBounds(3)) / 2;                 % obstruction center
    rec.zWake = seg3.Z(:) - zc;

    th3 = film3.THICK;
    rec.thickFree = th3(:, w);
    rec.thickWake = th3(:, w + 1);
    try
        thHH3 = film3.THICKHH;
        rec.thickWakeHH = thHH3(:, w + 1);
    catch err
        rec.message = strtrim(rec.message + " [diagnostic, not fatal] " + string(err.message));
    end
    wl3 = film3.WL;
    rec.WLfree = wl3(:, w);
    rec.WLwake = wl3(:, w + 1);

    rec.wakeWidth = s.solutionSets(3).inputSet.geometry.PERIM(w + 1);

    W1 = seg1.film(end).W;                                             % incoming film flow on the obstructed wall
    W3 = film3.W;
    obs = s.originalInputset.obs(1);
    perimRatio = obs.DIAMETER / s.originalInputset.geometry.PERIM(w);
    rec.massSplit = W3(1, w + 1) / (W1(end, w) * perimRatio);
    rec.wakeWLratio = rec.WLwake(1) / rec.WLfree(1);
catch err
    rec = addError(rec, "wake", err);
end

try
    rec.dryW = s.DRYWAKEW();
    rec.dryW = rec.dryW(:);
    idx = find(rec.dryW > 0, 1, 'first');
    if ~isempty(idx)
        rec.zDry = rec.zWake(idx);
    end
catch err
    rec = addError(rec, "dry wake", err);
end

if mode == "fullHT"
    try
        if ~isempty(s.htSolution) && isfield(s.htSolution, 'centerTemp')
            rec.Tcenter = s.htSolution.centerTemp(:);
        end
    catch err
        rec = addError(rec, "wall HT", err);
    end
end
end

function rec = addError(rec, where, err)
rec.status  = "error";
rec.message = strtrim(rec.message + " [" + where + "] " + string(err.message));
end
