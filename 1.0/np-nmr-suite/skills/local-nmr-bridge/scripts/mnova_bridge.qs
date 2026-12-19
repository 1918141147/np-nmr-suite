// Unified MestReNova CLI bridge for NP NMR Suite (v1.0.0)
// Runs headless via:
//   MestReNova.exe -nogui -w "<path>\mnova_bridge.qs" -sf "runBridge,<request.json>"
//
// Strictly read-only on source files:
//   - Always opens source .mnova or Bruker fid inside a fresh temporary Document()
//   - NEVER saves back over any source .mnova file; analyze1d only writes to new output paths
//   - Always destroys temporary Document and unlocks in finally{}
//
// Supported actions:
//   1. "summary"       : Single-launch combined 1D + 2D metadata/peaks + calibration hint
//   2. "slice2d"       : Extract 2D real matrix for (f1_range_ppm, f2_range_ppm) + scalar noise_sigma
//   3. "probe2d_batch" : Single-launch in-memory multi-target 2D signed SNR & t1-noise probe (0 CSV)
//   4. "slice1d"       : Extract 1D (ppm, real) curve
//   5. "predict"       : Headless NMRPredictor empirical 1H/13C shift screening
//   6. "analyze1d"     : SI-ready 1D 1H/13C peak picking + spec-guided/auto 1H integration
//                        (hidden title & 1D Y-axis, 3/4 13C height, no J-box clutter, 1D NMR text)

var NMRBridge = {};
NMRBridge.version = "1.3.0";

NMRBridge.text = function (v) {
    return (v === undefined || v === null) ? "" : String(v);
};

NMRBridge.num = function (v) {
    if (v === undefined || v === null || String(v).replace(/\s/g, "") === "") { return null; }
    var n = Number(v);
    return isFinite(n) ? n : null;
};

NMRBridge.safe = function (fn, warnings, label) {
    try {
        var val = fn();
        return val === undefined ? null : val;
    } catch (e) {
        if (warnings) { warnings.push(label + ": " + String(e)); }
        return null;
    }
};

NMRBridge.readUtf8 = function (path) {
    var f = new File(path), s;
    if (!f.open(File.ReadOnly)) { throw new Error("Cannot read file: " + path); }
    try {
        s = new TextStream(f);
        s.codec = "UTF-8";
        return s.readAll();
    } finally { f.close(); }
};

NMRBridge.writeUtf8 = function (path, content) {
    var f = new File(path), s;
    if (!f.open(File.WriteOnly)) { throw new Error("Cannot write file: " + path); }
    try {
        s = new TextStream(f);
        s.codec = "UTF-8";
        if (s.write(content) === false) { throw new Error("Write failed: " + path); }
        s.flush();
    } finally { f.close(); }
};

NMRBridge.peakTypeName = function (type) {
    var names = ["Compound", "Solvent", "Impurity", "Artifact", "CS_Ref", "Quantification_Ref"], i;
    for (i = 0; i < names.length; i++) {
        if (typeof Peak !== "undefined" && typeof Peak[names[i]] !== "undefined" && type === Peak[names[i]]) {
            return names[i];
        }
    }
    return "Unknown(" + NMRBridge.text(type) + ")";
};

NMRBridge.listJ = function (m, reduced) {
    var list = new JList(m.jList(reduced)), vals = [], i;
    for (i = 0; i < list.length; i++) { vals.push(NMRBridge.num(list.at(i))); }
    return vals;
};

NMRBridge.displayFreq = function (nucleus, freq) {
    if (freq === null || freq <= 0) { return null; }
    return nucleus === "13C" ? Math.round(freq / 5) * 5 : Math.round(freq);
};

NMRBridge.solventRef = function (solventName, nucleus) {
    var s = NMRBridge.text(solventName).toLowerCase().replace(/[^a-z0-9]/g, "");
    var table = {
        "cdcl3":  { "1H": 7.26, "13C": 77.16 },
        "chloroformd": { "1H": 7.26, "13C": 77.16 },
        "meod":   { "1H": 3.31, "13C": 49.00 },
        "cd3od":  { "1H": 3.31, "13C": 49.00 },
        "methanol": { "1H": 3.31, "13C": 49.00 },
        "dmso":   { "1H": 2.50, "13C": 39.52 },
        "dmsod6": { "1H": 2.50, "13C": 39.52 },
        "acetone": { "1H": 2.05, "13C": 29.84 },
        "acetoned6": { "1H": 2.05, "13C": 29.84 },
        "cd3cn":  { "1H": 1.94, "13C": 1.32 },
        "mecn":   { "1H": 1.94, "13C": 1.32 },
        "d2o":    { "1H": 4.79, "13C": null },
        "c6d6":   { "1H": 7.16, "13C": 128.06 },
        "pyridine": { "1H": 8.74, "13C": 150.35 },
        "pyridined5": { "1H": 8.74, "13C": 150.35 }
    };
    if (table[s] && table[s][nucleus] !== undefined) {
        return table[s][nucleus];
    }
    return null;
};

NMRBridge.checkCalibrationHint = function (solvent, nucleus, peaks) {
    var ref = NMRBridge.solventRef(solvent, nucleus);
    if (ref === null || !peaks || !peaks.length) {
        return { expected_solvent_ppm: ref, nearest_peak_ppm: null, offset_ppm: null, status: "unknown" };
    }
    var tol = (nucleus === "13C") ? 1.0 : 0.15;
    var best = null, bestDiff = 1e9, i, p, diff;
    for (i = 0; i < peaks.length; i++) {
        p = peaks[i];
        if (p.delta_ppm === null) { continue; }
        diff = Math.abs(p.delta_ppm - ref);
        if (diff < bestDiff) {
            bestDiff = diff;
            best = p;
        }
    }
    if (!best || bestDiff > tol) {
        return { expected_solvent_ppm: ref, nearest_peak_ppm: best ? best.delta_ppm : null, offset_ppm: null, status: "solvent_peak_not_found_in_list" };
    }
    var offset = best.delta_ppm - ref;
    var okTol = (nucleus === "13C") ? 0.08 : 0.015;
    return {
        expected_solvent_ppm: ref,
        nearest_peak_ppm: best.delta_ppm,
        nearest_peak_type: best.type,
        offset_ppm: Number(offset.toFixed(5)),
        status: Math.abs(offset) <= okTol ? "calibrated_ok" : "possible_offset_check_recommended"
    };
};

NMRBridge.integralHCount = function (r, multiplet) {
    var delta = multiplet.delta_ppm, cands = [], i, j, reg, low, high, members, od;
    if (delta === null || r.nucleus !== "1H") { return null; }
    for (i = 0; i < r.integrals.length; i++) {
        reg = r.integrals[i];
        if (reg.range_min_ppm === null || reg.range_max_ppm === null || reg.integral_normalized === null || reg.integral_normalized <= 0) { continue; }
        low = Math.min(reg.range_min_ppm, reg.range_max_ppm);
        high = Math.max(reg.range_min_ppm, reg.range_max_ppm);
        if (delta >= low && delta <= high) {
            members = 0;
            for (j = 0; j < r.multiplets.length; j++) {
                od = r.multiplets[j].delta_ppm;
                if (od !== null && od >= low && od <= high) { members++; }
            }
            if (members === 1) {
                cands.push({ width: high - low, val: reg.integral_normalized });
            }
        }
    }
    if (!cands.length) { return null; }
    cands.sort(function (a, b) { return a.width - b.width; });
    var count = Math.round(cands[0].val);
    return count > 0 ? count : null;
};

NMRBridge.median = function (arr) {
    if (!arr || !arr.length) { return 0; }
    var copy = arr.slice(0);
    copy.sort(function (a, b) { return a - b; });
    var mid = Math.floor(copy.length / 2);
    return (copy.length % 2 === 1) ? copy[mid] : 0.5 * (copy[mid - 1] + copy[mid]);
};

NMRBridge.robustSigma = function (arr) {
    if (!arr || !arr.length) { return 1.0; }
    var med = NMRBridge.median(arr), devs = [], i;
    for (i = 0; i < arr.length; i++) { devs.push(Math.abs(arr[i] - med)); }
    var sigma = 1.4826 * NMRBridge.median(devs);
    if (sigma <= 0) {
        var copy = arr.slice(0);
        copy.sort(function (a, b) { return a - b; });
        var p75 = copy[Math.min(copy.length - 1, Math.floor(0.75 * copy.length))];
        var p25 = copy[Math.max(0, Math.floor(0.25 * copy.length))];
        sigma = (p75 - p25) / 1.349;
    }
    return sigma > 1e-12 ? sigma : 1e-12;
};

NMRBridge.sampleGlobal2DBg = function (spec, n1, n2) {
    var samples = [];
    var rStep = Math.max(1, Math.floor(n1 / 64));
    var cStep = Math.max(1, Math.floor(n2 / 64));
    var r, c;
    for (r = 0; r < n1; r += rStep) {
        for (c = 0; c < n2; c += cStep) {
            samples.push(spec.real(r, c));
        }
    }
    return samples;
};

NMRBridge.extract1D = function (spec, ctx) {
    var w = [], i, list, m, p, ints, norm, entry;
    var nuc = NMRBridge.text(NMRBridge.safe(function () { return spec.nucleus(1, false); }, w, "nucleus"));
    var freq = NMRBridge.num(NMRBridge.safe(function () { return spec.frequency(1); }, w, "frequency"));
    var cnt = NMRBridge.num(NMRBridge.safe(function () { return spec.count(); }, w, "count"));
    var hz0 = NMRBridge.num(NMRBridge.safe(function () { return spec.hz(); }, w, "hz"));
    var sw = NMRBridge.num(NMRBridge.safe(function () { return spec.scaleWidth(); }, w, "scaleWidth"));
    var ppmHigh = (hz0 !== null && sw !== null && freq) ? (hz0 + sw) / freq : null;
    var ppmLow = (hz0 !== null && freq) ? hz0 / freq : null;

    var r = {
        page_number: ctx.page_number,
        page_title: ctx.page_title,
        item_number: ctx.item_number,
        stack_number: ctx.stack_number,
        spectrum_uuid: NMRBridge.text(NMRBridge.safe(function () { return spec.uuid; }, w, "uuid")),
        title: NMRBridge.text(NMRBridge.safe(function () { return spec.title; }, w, "title")),
        experiment_type: NMRBridge.text(NMRBridge.safe(function () { return spec.experimentType; }, w, "experimentType")),
        pulse_sequence: NMRBridge.text(NMRBridge.safe(function () { return spec.getParam("Pulse Sequence"); }, w, "pulse_sequence")),
        original_file: NMRBridge.text(NMRBridge.safe(function () { return spec.originalFileName; }, w, "originalFileName")),
        solvent: NMRBridge.text(NMRBridge.safe(function () { return spec.solventName(false); }, w, "solvent")),
        nucleus: nuc,
        frequency_mhz: freq,
        display_frequency_mhz: NMRBridge.displayFreq(nuc, freq),
        is_fid: Boolean(NMRBridge.safe(function () { return spec.isFID(1); }, w, "isFID")),
        point_count: cnt,
        ppm_high: ppmHigh,
        ppm_low: ppmLow,
        multiplets: [],
        peaks: [],
        integrals: [],
        warnings: w
    };

    if (r.is_fid) {
        w.push("Time-domain FID; process in Mnova before reading peaks.");
        return r;
    }

    list = NMRBridge.safe(function () { return spec.multiplets(); }, w, "multiplets");
    if (list) {
        for (i = 0; i < list.count; i++) {
            try {
                m = new Multiplet(list.at(i));
                entry = {
                    source_index: i + 1,
                    name: NMRBridge.text(m.name),
                    category: NMRBridge.text(m.category),
                    delta_ppm: NMRBridge.num(m.delta),
                    range_min_ppm: NMRBridge.num(m.rangeMin),
                    range_max_ppm: NMRBridge.num(m.rangeMax),
                    nH_stored: NMRBridge.num(m.nH),
                    j_hz_reduced: NMRBridge.safe(function () { return NMRBridge.listJ(m, true); }, w, "j_reduced"),
                    j_hz_all: NMRBridge.safe(function () { return NMRBridge.listJ(m, false); }, w, "j_all")
                };
                r.multiplets.push(entry);
            } catch (em) { w.push("multiplet " + (i + 1) + ": " + String(em)); }
        }
    }

    list = NMRBridge.safe(function () { return spec.peaks(); }, w, "peaks");
    if (list) {
        for (i = 0; i < list.count; i++) {
            try {
                p = new Peak(list.at(i));
                r.peaks.push({
                    source_index: i + 1,
                    delta_ppm: NMRBridge.num(p.delta(1)),
                    intensity: NMRBridge.num(p.intensity),
                    type: NMRBridge.peakTypeName(p.type),
                    annotation: NMRBridge.text(p.annotation)
                });
            } catch (ep) { w.push("peak " + (i + 1) + ": " + String(ep)); }
        }
    }

    ints = NMRBridge.safe(function () { return spec.integrals(); }, w, "integrals");
    norm = ints ? NMRBridge.num(ints.normValue) : null;
    r.integral_norm_factor = norm;
    if (ints) {
        for (i = 0; i < ints.count; i++) {
            try {
                var iv = new Integral(ints.at(i));
                r.integrals.push({
                    source_index: i + 1,
                    range_min_ppm: NMRBridge.num(iv.rangeMin(1)),
                    range_max_ppm: NMRBridge.num(iv.rangeMax(1)),
                    integral_raw: NMRBridge.num(iv.integralValue(1)),
                    integral_normalized: (norm !== null && norm !== 0) ? NMRBridge.num(iv.integralValue(norm)) : null
                });
            } catch (ei) { w.push("integral " + (i + 1) + ": " + String(ei)); }
        }
    }

    for (i = 0; i < r.multiplets.length; i++) {
        r.multiplets[i].h_count_from_integral = NMRBridge.integralHCount(r, r.multiplets[i]);
    }

    r.stored_peak_count = r.peaks.length;
    r.stored_multiplet_count = r.multiplets.length;
    r.stored_integral_count = r.integrals.length;
    r.calibration_check = NMRBridge.checkCalibrationHint(r.solvent, r.nucleus, r.peaks);
    return r;
};

NMRBridge.extract2D = function (spec, ctx) {
    var w = [], i, peakList, pk;
    function dimInfo(idx) {
        var freq = NMRBridge.num(NMRBridge.safe(function () { return spec.frequency(idx); }, w, "freq" + idx));
        var hz0 = NMRBridge.num(NMRBridge.safe(function () { return spec.hz(idx); }, w, "hz" + idx));
        var sw = NMRBridge.num(NMRBridge.safe(function () { return spec.scaleWidth(idx); }, w, "sw" + idx));
        return {
            index: idx,
            axis_role: idx === 1 ? "F1_indirect_row" : "F2_direct_col",
            nucleus: NMRBridge.text(NMRBridge.safe(function () { return spec.nucleus(idx, false); }, w, "nuc" + idx)),
            frequency_mhz: freq,
            point_count: NMRBridge.num(NMRBridge.safe(function () { return spec.count(idx); }, w, "count" + idx)),
            ppm_low: (hz0 !== null && freq) ? hz0 / freq : null,
            ppm_high: (hz0 !== null && sw !== null && freq) ? (hz0 + sw) / freq : null,
            is_fid: Boolean(NMRBridge.safe(function () { return spec.isFID(idx); }, w, "isFID" + idx))
        };
    }

    var d1 = dimInfo(1);
    var d2 = dimInfo(2);
    var r = {
        page_number: ctx.page_number,
        page_title: ctx.page_title,
        item_number: ctx.item_number,
        stack_number: ctx.stack_number,
        spectrum_uuid: NMRBridge.text(NMRBridge.safe(function () { return spec.uuid; }, w, "uuid")),
        title: NMRBridge.text(NMRBridge.safe(function () { return spec.title; }, w, "title")),
        experiment_type: NMRBridge.text(NMRBridge.safe(function () { return spec.experimentType; }, w, "experimentType")),
        pulse_sequence: NMRBridge.text(NMRBridge.safe(function () { return spec.getParam("Pulse Sequence"); }, w, "pulse_sequence")),
        original_file: NMRBridge.text(NMRBridge.safe(function () { return spec.originalFileName; }, w, "originalFileName")),
        solvent: NMRBridge.text(NMRBridge.safe(function () { return spec.solventName(false); }, w, "solvent")),
        dimensions: [d1, d2],
        matrix_readable: (!d1.is_fid && !d2.is_fid && d1.point_count > 0 && d2.point_count > 0),
        peaks: [],
        warnings: w
    };

    peakList = NMRBridge.safe(function () { return spec.peaks(); }, w, "2d_peaks");
    if (peakList) {
        for (i = 0; i < peakList.count; i++) {
            try {
                pk = new Peak(peakList.at(i));
                var inten = NMRBridge.num(pk.intensity);
                r.peaks.push({
                    source_index: i + 1,
                    f1_dim1_ppm: NMRBridge.num(pk.delta(1)),
                    f2_dim2_ppm: NMRBridge.num(pk.delta(2)),
                    intensity: inten,
                    intensity_sign: inten === null ? "unknown" : (inten > 0 ? "positive" : (inten < 0 ? "negative" : "zero")),
                    peak_type: NMRBridge.text(NMRBridge.safe(function () { return pk.typeToString(); }, w, "type")),
                    annotation: NMRBridge.text(pk.annotation)
                });
            } catch (ep) { w.push("2d peak " + (i + 1) + ": " + String(ep)); }
        }
    }
    r.stored_peak_count = r.peaks.length;
    if (!r.stored_peak_count && r.matrix_readable) {
        w.push("No stored 2D peak list, but raw 2D real matrix IS readable via probe/zoom.");
    }
    return r;
};

NMRBridge.findSpectrum = function (doc, targetDim, req) {
    var pages = doc.pages(), p, j, k, items, spec, cnt;
    var reqPage = req.page_number ? Number(req.page_number) : null;
    var reqType = req.spectrum_type ? String(req.spectrum_type).toUpperCase() : "";
    var reqNuc = req.nucleus ? String(req.nucleus).toUpperCase() : "";

    var candidates = [];
    for (p = 0; p < pages.length; p++) {
        if (reqPage !== null && (p + 1) !== reqPage) { continue; }
        items = pages[p].itemsByName("NMR Spectrum");
        for (j = 0; j < items.length; j++) {
            spec = new NMRSpectrum(items[j]);
            if (!spec.isValid() || spec.dimCount !== targetDim) { continue; }
            cnt = NMRBridge.num(spec.specCount);
            if (!cnt || cnt < 1) { cnt = 1; }
            for (k = 0; k < cnt; k++) {
                if (cnt > 1) { spec.curSpecIndex = k; }
                var expStr = (NMRBridge.text(spec.experimentType) + " " + NMRBridge.text(spec.getParam("Pulse Sequence")) + " " + NMRBridge.text(spec.title)).toUpperCase();
                var nucStr = NMRBridge.text(spec.nucleus(1, false)).toUpperCase();
                var match = true;
                if (reqType && expStr.indexOf(reqType) < 0) { match = false; }
                if (reqNuc && nucStr !== reqNuc) { match = false; }
                if (match) {
                    candidates.push({ spec: spec, page_number: p + 1, item_number: j + 1, stack_number: k + 1 });
                }
            }
        }
    }
    if (!candidates.length) {
        throw new Error("No matching " + targetDim + "D spectrum found (page=" + reqPage + ", type=" + reqType + ", nucleus=" + reqNuc + ")");
    }
    return candidates[0];
};

NMRBridge.actionSummary = function (req) {
    var doc = null, locked = false;
    try {
        var t0 = (new Date()).getTime();
        doc = new Document();
        Application.lockDocument(doc);
        locked = true;
        if (!serialization.open(req.source_path, "mnpag")) {
            throw new Error("Failed to open .mnova: " + req.source_path);
        }
        var pages = doc.pages(), i, j, k, items, spec, cnt, origIdx;
        var out = {
            schema: "antigravity-nmr-bridge/1.2",
            engine: "mnova14-nogui",
            bridge_version: NMRBridge.version,
            source_path: req.source_path,
            generated_at: String(new Date()),
            page_count: pages.length,
            spectra_1d: [],
            spectra_2d: [],
            errors: []
        };
        for (i = 0; i < pages.length; i++) {
            items = pages[i].itemsByName("NMR Spectrum");
            for (j = 0; j < items.length; j++) {
                spec = null;
                origIdx = null;
                try {
                    spec = new NMRSpectrum(items[j]);
                    if (!spec.isValid()) { continue; }
                    origIdx = spec.curSpecIndex;
                    cnt = NMRBridge.num(spec.specCount);
                    if (!cnt || cnt < 1) { cnt = 1; }
                    for (k = 0; k < cnt; k++) {
                        if (cnt > 1) { spec.curSpecIndex = k; }
                        var ctx = {
                            page_number: i + 1,
                            page_title: NMRBridge.text(pages[i].title).replace(/[\r\n]+/g, " "),
                            item_number: j + 1,
                            stack_number: k + 1
                        };
                        if (spec.dimCount === 1) {
                            out.spectra_1d.push(NMRBridge.extract1D(spec, ctx));
                        } else if (spec.dimCount === 2) {
                            out.spectra_2d.push(NMRBridge.extract2D(spec, ctx));
                        }
                    }
                } catch (es) {
                    out.errors.push("Page " + (i + 1) + " item " + (j + 1) + ": " + String(es));
                } finally {
                    if (spec && origIdx !== null && origIdx !== undefined) {
                        try { if (spec.curSpecIndex !== origIdx) { spec.curSpecIndex = origIdx; } } catch (er) {}
                    }
                }
            }
        }
        out.elapsed_ms = (new Date()).getTime() - t0;
        NMRBridge.writeUtf8(req.output_json, JSON.stringify(out));
        return { output_json: req.output_json, elapsed_ms: out.elapsed_ms };
    } finally {
        if (doc) { try { doc.destroy(); } catch (ed) {} }
        if (locked) { try { Application.unlockDocument(); } catch (eu) {} }
    }
};

NMRBridge.actionSlice2D = function (req) {
    var doc = null, locked = false;
    try {
        var t0 = (new Date()).getTime();
        doc = new Document();
        Application.lockDocument(doc);
        locked = true;
        if (!serialization.open(req.source_path, "mnpag")) {
            throw new Error("Failed to open .mnova: " + req.source_path);
        }
        var found = NMRBridge.findSpectrum(doc, 2, req);
        var spec = found.spec;
        var n1 = spec.count(1), n2 = spec.count(2);
        var nuc1 = NMRBridge.text(spec.nucleus(1, false));
        var nuc2 = NMRBridge.text(spec.nucleus(2, false));

        var f1Low = req.f1_range_ppm ? Math.min(req.f1_range_ppm[0], req.f1_range_ppm[1]) : null;
        var f1High = req.f1_range_ppm ? Math.max(req.f1_range_ppm[0], req.f1_range_ppm[1]) : null;
        var f2Low = req.f2_range_ppm ? Math.min(req.f2_range_ppm[0], req.f2_range_ppm[1]) : null;
        var f2High = req.f2_range_ppm ? Math.max(req.f2_range_ppm[0], req.f2_range_ppm[1]) : null;

        var rMin = 0, rMax = n1 - 1, cMin = 0, cMax = n2 - 1;
        if (f1Low !== null && f1High !== null) {
            var p1a = Math.round(spec.unitsToUnits("ppm", "pt", f1High, 1));
            var p1b = Math.round(spec.unitsToUnits("ppm", "pt", f1Low, 1));
            rMin = Math.max(0, Math.min(n1 - 1, Math.min(p1a, p1b)));
            rMax = Math.max(0, Math.min(n1 - 1, Math.max(p1a, p1b)));
        }
        if (f2Low !== null && f2High !== null) {
            var p2a = Math.round(spec.unitsToUnits("ppm", "pt", f2High, 2));
            var p2b = Math.round(spec.unitsToUnits("ppm", "pt", f2Low, 2));
            cMin = Math.max(0, Math.min(n2 - 1, Math.min(p2a, p2b)));
            cMax = Math.max(0, Math.min(n2 - 1, Math.max(p2a, p2b)));
        }

        var maxPtsPerAxis = req.max_points_per_axis ? Number(req.max_points_per_axis) : 512;
        var rStride = Math.max(1, Math.ceil((rMax - rMin + 1) / maxPtsPerAxis));
        var cStride = Math.max(1, Math.ceil((cMax - cMin + 1) / maxPtsPerAxis));
        var globalSigma = NMRBridge.robustSigma(NMRBridge.sampleGlobal2DBg(spec, n1, n2));

        var f = new File(req.output_csv);
        if (!f.open(File.WriteOnly)) { throw new Error("Cannot write CSV: " + req.output_csv); }
        var rowCount = 0, colCount = 0, r, c;
        try {
            var st = new TextStream(f);
            st.codec = "UTF-8";
            var hdr = ["f1_ppm"];
            for (c = cMin; c <= cMax; c += cStride) {
                hdr.push(spec.unitsToUnits("pt", "ppm", c, 2).toFixed(5));
                colCount++;
            }
            st.writeln(hdr.join(","));
            var buf = [];
            for (r = rMin; r <= rMax; r += rStride) {
                var row = [spec.unitsToUnits("pt", "ppm", r, 1).toFixed(4)];
                for (c = cMin; c <= cMax; c += cStride) {
                    row.push(spec.real(r, c).toFixed(3));
                }
                buf.push(row.join(","));
                rowCount++;
                if (buf.length >= 100) { st.writeln(buf.join("\n")); buf = []; }
            }
            if (buf.length > 0) { st.writeln(buf.join("\n")); }
            st.flush();
        } finally { f.close(); }

        var meta = {
            schema: "antigravity-nmr-slice2d/1.2",
            engine: "mnova14-nogui",
            source_path: req.source_path,
            page_number: found.page_number,
            title: NMRBridge.text(spec.title),
            experiment_type: NMRBridge.text(spec.experimentType),
            pulse_sequence: NMRBridge.text(spec.getParam("Pulse Sequence")),
            solvent: NMRBridge.text(spec.solventName(false)),
            f1_nucleus: nuc1,
            f2_nucleus: nuc2,
            f1_full_count: n1,
            f2_full_count: n2,
            f1_freq_mhz: NMRBridge.num(spec.frequency(1)),
            f2_freq_mhz: NMRBridge.num(spec.frequency(2)),
            pt_range_f1: [rMin, rMax, rStride],
            pt_range_f2: [cMin, cMax, cStride],
            grid_shape: [rowCount, colCount],
            global_noise_sigma: Number(globalSigma.toFixed(6)),
            output_csv: req.output_csv,
            elapsed_ms: (new Date()).getTime() - t0
        };
        NMRBridge.writeUtf8(req.output_json, JSON.stringify(meta));
        return { output_json: req.output_json, output_csv: req.output_csv, elapsed_ms: meta.elapsed_ms };
    } finally {
        if (doc) { try { doc.destroy(); } catch (ed) {} }
        if (locked) { try { Application.unlockDocument(); } catch (eu) {} }
    }
};

NMRBridge.actionProbe2DBatch = function (req) {
    var doc = null, locked = false;
    try {
        var t0 = (new Date()).getTime();
        doc = new Document();
        Application.lockDocument(doc);
        locked = true;
        if (!serialization.open(req.source_path, "mnpag")) {
            throw new Error("Failed to open .mnova: " + req.source_path);
        }
        var found = NMRBridge.findSpectrum(doc, 2, req);
        var spec = found.spec;
        var n1 = spec.count(1), n2 = spec.count(2);
        var nuc1 = NMRBridge.text(spec.nucleus(1, false));
        var nuc2 = NMRBridge.text(spec.nucleus(2, false));
        var globalSigma = NMRBridge.robustSigma(NMRBridge.sampleGlobal2DBg(spec, n1, n2));

        var targets = req.targets || [];
        var results = [], ti;
        for (ti = 0; ti < targets.length; ti++) {
            var tgt = targets[ti];
            var f1c = Number(tgt.f1_ppm), f2c = Number(tgt.f2_ppm);
            var f1w = Number(tgt.f1_window), f2w = Number(tgt.f2_window);
            var p1a = Math.round(spec.unitsToUnits("ppm", "pt", f1c + f1w, 1));
            var p1b = Math.round(spec.unitsToUnits("ppm", "pt", f1c - f1w, 1));
            var p2a = Math.round(spec.unitsToUnits("ppm", "pt", f2c + f2w, 2));
            var p2b = Math.round(spec.unitsToUnits("ppm", "pt", f2c - f2w, 2));
            var rMin = Math.max(0, Math.min(n1 - 1, Math.min(p1a, p1b)));
            var rMax = Math.max(0, Math.min(n1 - 1, Math.max(p1a, p1b)));
            var cMin = Math.max(0, Math.min(n2 - 1, Math.min(p2a, p2b)));
            var cMax = Math.max(0, Math.min(n2 - 1, Math.max(p2a, p2b)));

            var maxVal = -1e30, minVal = 1e30, maxR = rMin, maxC = cMin, minR = rMin, minC = cMin, r, c, v;
            for (r = rMin; r <= rMax; r++) {
                for (c = cMin; c <= cMax; c++) {
                    v = spec.real(r, c);
                    if (v > maxVal) { maxVal = v; maxR = r; maxC = c; }
                    if (v < minVal) { minVal = v; minR = r; minC = c; }
                }
            }
            var domC = (Math.abs(minVal) > Math.abs(maxVal)) ? minC : maxC;
            var s1a = Math.round(spec.unitsToUnits("ppm", "pt", f1c + 4.0 * f1w, 1));
            var s1b = Math.round(spec.unitsToUnits("ppm", "pt", f1c - 4.0 * f1w, 1));
            var srMin = Math.max(0, Math.min(n1 - 1, Math.min(s1a, s1b)));
            var srMax = Math.max(0, Math.min(n1 - 1, Math.max(s1a, s1b)));
            var srStep = Math.max(1, Math.floor((srMax - srMin + 1) / 128));
            var colVals = [];
            for (r = srMin; r <= srMax; r += srStep) { colVals.push(spec.real(r, domC)); }
            var colSigma = NMRBridge.robustSigma(colVals);
            var t1Ratio = colSigma / globalSigma;

            var rowRes = {
                target: [Number(f2c.toFixed(4)), Number(f1c.toFixed(3))],
                pos_snr: Number((maxVal / globalSigma).toFixed(1)),
                pos_snr_t1: Number((maxVal / colSigma).toFixed(1)),
                pos_at: [Number(spec.unitsToUnits("pt", "ppm", maxC, 2).toFixed(4)), Number(spec.unitsToUnits("pt", "ppm", maxR, 1).toFixed(2))],
                neg_snr: Number((minVal / globalSigma).toFixed(1)),
                neg_snr_t1: Number((minVal / colSigma).toFixed(1)),
                neg_at: [Number(spec.unitsToUnits("pt", "ppm", minC, 2).toFixed(4)), Number(spec.unitsToUnits("pt", "ppm", minR, 1).toFixed(2))],
                t1_ratio: Number(t1Ratio.toFixed(2)),
                t1_warn: (t1Ratio > 2.5)
            };
            if (tgt.label) { rowRes.label = String(tgt.label); }
            results.push(rowRes);
        }

        var out = {
            schema: "antigravity-nmr-probe-batch/1.2",
            engine: "mnova14-nogui",
            source: NMRBridge.text(req.source_path).replace(/^.*[\\\/]/, ""),
            exp: NMRBridge.text(spec.experimentType),
            axes: "F2:" + nuc2 + ", F1:" + nuc1,
            global_sigma: Number(globalSigma.toFixed(4)),
            count: results.length,
            probes: results,
            elapsed_ms: (new Date()).getTime() - t0
        };
        NMRBridge.writeUtf8(req.output_json, JSON.stringify(out));
        return { output_json: req.output_json, elapsed_ms: out.elapsed_ms };
    } finally {
        if (doc) { try { doc.destroy(); } catch (ed) {} }
        if (locked) { try { Application.unlockDocument(); } catch (eu) {} }
    }
};

NMRBridge.actionSlice1D = function (req) {
    var doc = null, locked = false;
    try {
        var t0 = (new Date()).getTime();
        doc = new Document();
        Application.lockDocument(doc);
        locked = true;
        if (!serialization.open(req.source_path, "mnpag")) {
            throw new Error("Failed to open .mnova: " + req.source_path);
        }
        var found = NMRBridge.findSpectrum(doc, 1, req);
        var spec = found.spec;
        var n = spec.count(), freq = spec.frequency(1), hz0 = spec.hz(), sw = spec.scaleWidth();
        var ppm0 = (hz0 + sw) / freq, dPpm = (-sw / n) / freq;
        var low = req.ppm_range ? Math.min(req.ppm_range[0], req.ppm_range[1]) : null;
        var high = req.ppm_range ? Math.max(req.ppm_range[0], req.ppm_range[1]) : null;

        var f = new File(req.output_csv);
        if (!f.open(File.WriteOnly)) { throw new Error("Cannot write CSV: " + req.output_csv); }
        var written = 0, pt, ppm, buf = [];
        try {
            var st = new TextStream(f);
            st.codec = "UTF-8";
            st.writeln("ppm,real");
            for (pt = 0; pt < n; pt++) {
                ppm = ppm0 + pt * dPpm;
                if (low !== null && (ppm < low || ppm > high)) { continue; }
                buf.push(ppm.toFixed(6) + "," + spec.real(pt).toFixed(4));
                written++;
                if (buf.length >= 2000) { st.writeln(buf.join("\n")); buf = []; }
            }
            if (buf.length > 0) { st.writeln(buf.join("\n")); }
            st.flush();
        } finally { f.close(); }

        var meta = {
            schema: "antigravity-nmr-slice1d/1.2",
            engine: "mnova14-nogui",
            source_path: req.source_path,
            page_number: found.page_number,
            title: NMRBridge.text(spec.title),
            nucleus: NMRBridge.text(spec.nucleus(1, false)),
            experiment_type: NMRBridge.text(spec.experimentType),
            solvent: NMRBridge.text(spec.solventName(false)),
            freq_mhz: freq,
            full_count: n,
            written_points: written,
            output_csv: req.output_csv,
            elapsed_ms: (new Date()).getTime() - t0
        };
        NMRBridge.writeUtf8(req.output_json, JSON.stringify(meta));
        return { output_json: req.output_json, output_csv: req.output_csv, elapsed_ms: meta.elapsed_ms };
    } finally {
        if (doc) { try { doc.destroy(); } catch (ed) {} }
        if (locked) { try { Application.unlockDocument(); } catch (eu) {} }
    }
};

NMRBridge.actionPredict = function (req) {
    var doc = null, locked = false;
    try {
        var t0 = (new Date()).getTime();
        doc = new Document();
        Application.lockDocument(doc);
        locked = true;
        var mol = null;
        if (req.mol_path) {
            if (serialization.open(req.mol_path, "mol")) {
                var pages = doc.pages();
                if (pages.length > 0) {
                    var ms = pages[0].itemsByName("Molecule");
                    if (ms && ms.length > 0) { mol = new Molecule(ms[0]); }
                }
            }
        } else if (req.smiles && Application.molecule && typeof Application.molecule.importSMILES === "function") {
            var mid = Application.molecule.importSMILES(String(req.smiles));
            if (mid !== undefined && mid !== null) {
                var item = doc.getItem(mid);
                if (item) { mol = new Molecule(item); }
            }
        }
        if (!mol || !mol.isValid()) {
            throw new Error("Unable to load molecule for prediction");
        }
        var nuclei = req.nuclei || ["13C", "1H"];
        var predResults = {}, ni, nuc;
        for (ni = 0; ni < nuclei.length; ni++) {
            nuc = String(nuclei[ni]);
            var spcId = NMRPredictor.predict(mol, nuc);
            var spcItem = spcId ? doc.getItem(spcId) : null;
            var peaks = [];
            if (spcItem) {
                var ps = new NMRSpectrum(spcItem);
                if (ps.isValid()) {
                    var n = ps.count(), freq = ps.frequency(1), hz0 = ps.hz(), sw = ps.scaleWidth();
                    var ppm0 = (hz0 + sw) / freq, dPpm = (-sw / n) / freq;
                    var maxInt = 0, idx, v;
                    for (idx = 0; idx < n; idx++) { v = ps.real(idx); if (v > maxInt) { maxInt = v; } }
                    var thresh = maxInt * 0.02;
                    for (idx = 1; idx < n - 1; idx++) {
                        v = ps.real(idx);
                        if (v >= thresh && v >= ps.real(idx - 1) && v > ps.real(idx + 1)) {
                            peaks.push([Number((ppm0 + idx * dPpm).toFixed(2)), Number((v / maxInt).toFixed(2))]);
                        }
                    }
                }
            }
            predResults[nuc] = peaks;
        }
        var out = {
            schema: "antigravity-nmr-predict/1.2",
            engine: "mnova14-nmrpredict",
            atom_count: mol.atomCount,
            peaks_ppm_relint: predResults,
            elapsed_ms: (new Date()).getTime() - t0
        };
        NMRBridge.writeUtf8(req.output_json, JSON.stringify(out));
        return { output_json: req.output_json, elapsed_ms: out.elapsed_ms };
    } finally {
        if (doc) { try { doc.destroy(); } catch (ed) {} }
        if (locked) { try { Application.unlockDocument(); } catch (eu) {} }
    }
};

// =====================================================================
// HELPERS FOR ACTION 6 (v1.0.0): SI Styling + Spec-Guided 1H Integration
// =====================================================================
NMRBridge.isSolvent13CPeak = function (delta, solv) {
    var s = NMRBridge.text(solv).toLowerCase().replace(/[^a-z0-9]/g, "");
    if (s.indexOf("cdcl3") >= 0 || s.indexOf("chloroform") >= 0) { return delta >= 76.0 && delta <= 78.3; }
    if (s.indexOf("meod") >= 0 || s.indexOf("cd3od") >= 0 || s.indexOf("methanol") >= 0) { return delta >= 47.5 && delta <= 50.5; }
    if (s.indexOf("dmso") >= 0) { return delta >= 38.5 && delta <= 40.6; }
    if (s.indexOf("acetone") >= 0) { return (delta >= 28.8 && delta <= 30.8) || (delta >= 205.0 && delta <= 207.5); }
    if (s.indexOf("cd3cn") >= 0 || s.indexOf("mecn") >= 0) { return (delta >= 0.3 && delta <= 2.3) || (delta >= 117.0 && delta <= 119.5); }
    if (s.indexOf("c6d6") >= 0 || s.indexOf("benzene") >= 0) { return delta >= 127.0 && delta <= 129.2; }
    if (s.indexOf("pyridine") >= 0) { return (delta >= 122.0 && delta <= 125.0) || (delta >= 134.0 && delta <= 137.0) || (delta >= 149.0 && delta <= 152.0); }
    return false;
};

NMRBridge.solvent1HGuards = function (solv) {
    // Hard residual solvent + TMS exclusions (never integrate across these unless a signal sits directly on them)
    var guards = [{ name: "TMS", ppm: 0.0, half: 0.035, hard: true }];
    var s = NMRBridge.text(solv).toLowerCase().replace(/[^a-z0-9]/g, "");
    if (s.indexOf("cdcl3") >= 0 || s.indexOf("chloroform") >= 0) {
        guards.push({ name: "CDCl3", ppm: 7.26, half: 0.035, hard: true });
        guards.push({ name: "H2O", ppm: 1.56, half: 0.025, hard: false });
    } else if (s.indexOf("meod") >= 0 || s.indexOf("cd3od") >= 0 || s.indexOf("methanol") >= 0) {
        guards.push({ name: "CD3OD", ppm: 3.31, half: 0.035, hard: true });
        guards.push({ name: "H2O", ppm: 4.87, half: 0.060, hard: false });
    } else if (s.indexOf("dmso") >= 0) {
        guards.push({ name: "DMSO", ppm: 2.50, half: 0.035, hard: true });
        guards.push({ name: "H2O", ppm: 3.33, half: 0.050, hard: false });
    } else if (s.indexOf("acetone") >= 0) {
        guards.push({ name: "Acetone", ppm: 2.05, half: 0.035, hard: true });
        guards.push({ name: "H2O", ppm: 2.84, half: 0.040, hard: false });
    } else if (s.indexOf("cd3cn") >= 0 || s.indexOf("mecn") >= 0) {
        guards.push({ name: "CD3CN", ppm: 1.94, half: 0.035, hard: true });
        guards.push({ name: "H2O", ppm: 2.13, half: 0.040, hard: false });
    } else if (s.indexOf("c6d6") >= 0 || s.indexOf("benzene") >= 0) {
        guards.push({ name: "C6D6", ppm: 7.16, half: 0.035, hard: true });
    } else if (s.indexOf("pyridine") >= 0) {
        guards.push({ name: "Pyr", ppm: 8.74, half: 0.04, hard: true });
        guards.push({ name: "Pyr", ppm: 7.58, half: 0.04, hard: true });
        guards.push({ name: "Pyr", ppm: 7.22, half: 0.04, hard: true });
    }
    return guards;
};

NMRBridge.extractSaved1HMultiplets = function (spec) {
    var out = [], list, i, m, js;
    try {
        list = spec.multiplets();
        if (!list || !list.count) { return out; }
        for (i = 0; i < list.count; i++) {
            m = new Multiplet(list.at(i));
            js = [];
            try { js = NMRBridge.listJ(m, true); } catch (ej) {}
            out.push({
                delta: NMRBridge.num(m.delta),
                range_min: NMRBridge.num(m.rangeMin),
                range_max: NMRBridge.num(m.rangeMax),
                category: NMRBridge.text(m.category) || "m",
                nH: NMRBridge.num(m.nH),
                j_hz: js
            });
        }
        out.sort(function (a, b) { return (b.delta || 0) - (a.delta || 0); });
    } catch (e) {}
    return out;
};

NMRBridge.buildSpecGuidedIntegrals = function (spec, specProtons, refPpm, refH, solvName) {
    var n = NMRBridge.num(spec.count());
    var freq = NMRBridge.num(spec.frequency(1));
    var hz0 = NMRBridge.num(spec.hz());
    var sw = NMRBridge.num(spec.scaleWidth());
    if (!n || n < 16 || !freq || hz0 === null || sw === null) {
        throw new Error("1D 1H trace unavailable for spec-guided integration");
    }
    var ppm0 = (hz0 + sw) / freq;
    var dPpm = (-sw / n) / freq; // negative: index increases as ppm decreases

    function ppmToIdx(p) {
        var idx = Math.round((p - ppm0) / dPpm);
        if (idx < 0) { idx = 0; }
        if (idx >= n) { idx = n - 1; }
        return idx;
    }
    function idxToPpm(idx) { return ppm0 + idx * dPpm; }

    // Cache full 1D real array once for ultra-fast valley/foot analysis
    var y = new Array(n), i;
    for (i = 0; i < n; i++) { y[i] = spec.real(i); }

    // Robust baseline noise sigma from 2048 evenly spaced samples
    var bgSamples = [], step = Math.max(1, Math.floor(n / 2048));
    for (i = 0; i < n; i += step) { bgSamples.push(y[i]); }
    var bgMed = NMRBridge.median(bgSamples);
    var sigma = NMRBridge.robustSigma(bgSamples);

    function localMax(loPpm, hiPpm) {
        var i1 = ppmToIdx(hiPpm), i2 = ppmToIdx(loPpm);
        var a = Math.min(i1, i2), b = Math.max(i1, i2);
        var bestI = a, bestV = y[a], k;
        for (k = a; k <= b; k++) {
            if (y[k] > bestV) { bestV = y[k]; bestI = k; }
        }
        return { idx: bestI, ppm: idxToPpm(bestI), val: bestV - bgMed };
    }
    function localMin(loPpm, hiPpm) {
        var i1 = ppmToIdx(hiPpm), i2 = ppmToIdx(loPpm);
        var a = Math.min(i1, i2), b = Math.max(i1, i2);
        var bestI = a, bestV = y[a], k;
        for (k = a; k <= b; k++) {
            if (y[k] < bestV) { bestV = y[k]; bestI = k; }
        }
        return { idx: bestI, ppm: idxToPpm(bestI), val: bestV - bgMed };
    }

    // 1. Sort spec protons descending by center_ppm and snap to actual trace apex
    var sorted = specProtons.slice(0);
    sorted.sort(function (a, b) { return b.center_ppm - a.center_ppm; });

    var present = [], skippedAbsent = [];
    for (i = 0; i < sorted.length; i++) {
        var s = sorted[i];
        var probeHalf = Math.min(0.030, Math.max(0.015, s.half_span_ppm));
        var mx = localMax(s.center_ppm - probeHalf, s.center_ppm + probeHalf);
        if (s.exchangeable && mx.val < Math.max(4.0 * sigma, 1e-6)) {
            skippedAbsent.push(s.label + "@" + s.center_ppm.toFixed(2));
            continue;
        }
        present.push({
            label: s.label,
            pos: s.pos,
            ctype: s.ctype,
            center_ppm: s.center_ppm,
            half_span_ppm: s.half_span_ppm,
            expected_h: s.expected_h,
            exchangeable: Boolean(s.exchangeable),
            overlapped_hint: Boolean(s.overlapped_hint),
            apex_ppm: mx.ppm,
            apex_val: Math.max(mx.val, 0)
        });
    }
    if (!present.length) {
        return { norm_mode: "spec_no_signals_found", audit: [], skipped_absent: skippedAbsent };
    }

    // 2. Physics-guided split vs merge: keep CH3/CH2/CH separate whenever a real valley exists!
    var groups = [[present[0]]];
    for (i = 1; i < present.length; i++) {
        var cur = present[i];
        var lastGrp = groups[groups.length - 1];
        var prev = lastGrp[lastGrp.length - 1];
        var gap = prev.center_ppm - cur.center_ppm;
        var spanSum = prev.half_span_ppm + cur.half_span_ppm;

        var shouldMerge = false;
        if (gap < 0.012) {
            shouldMerge = true;
        } else if (gap < Math.min(spanSum, 0.060)) {
            var hiA = Math.max(prev.apex_ppm, cur.apex_ppm);
            var loA = Math.min(prev.apex_ppm, cur.apex_ppm);
            if (hiA - loA < 0.004) {
                shouldMerge = true;
            } else {
                var valObj = localMin(loA, hiA);
                var refApex = Math.min(prev.apex_val, cur.apex_val);
                var vRatio = refApex > 0 ? (valObj.val / refApex) : 1.0;
                // Merge only if valley stays above 28% of the smaller neighbor apex (true overlap)
                if (vRatio > 0.28) { shouldMerge = true; }
            }
        }
        if (shouldMerge) {
            lastGrp.push(cur);
        } else {
            groups.push([cur]);
        }
    }

    // Precompute hard valley dividers strictly between adjacent separate groups
    var dividers = []; // dividers[g] sits between groups[g] (higher ppm) and groups[g+1] (lower ppm)
    for (i = 0; i < groups.length - 1; i++) {
        var gHi = groups[i], gLo = groups[i + 1];
        var pHi = gHi[gHi.length - 1].apex_ppm;
        var pLo = gLo[0].apex_ppm;
        if (pHi <= pLo) {
            pHi = gHi[gHi.length - 1].center_ppm;
            pLo = gLo[0].center_ppm;
        }
        var midMin = localMin(Math.min(pLo, pHi), Math.max(pLo, pHi));
        dividers.push(midMin.ppm);
    }

    var guards = NMRBridge.solvent1HGuards(solvName);

    // 3. Refine exact left/right integration brackets for each group
    var regions = [];
    for (i = 0; i < groups.length; i++) {
        var grp = groups[i], gi;
        var hiCore = -1e9, loCore = 1e9, maxApex = 0, hiApex = -1e9, loApex = 1e9;
        var expH = 0, hasExch = false, labels = [];
        for (gi = 0; gi < grp.length; gi++) {
            var sg = grp[gi];
            if (sg.center_ppm + sg.half_span_ppm > hiCore) { hiCore = sg.center_ppm + sg.half_span_ppm; }
            if (sg.center_ppm - sg.half_span_ppm < loCore) { loCore = sg.center_ppm - sg.half_span_ppm; }
            if (sg.apex_ppm > hiApex) { hiApex = sg.apex_ppm; }
            if (sg.apex_ppm < loApex) { loApex = sg.apex_ppm; }
            if (sg.apex_val > maxApex) { maxApex = sg.apex_val; }
            expH += sg.expected_h;
            if (sg.exchangeable) { hasExch = true; }
            labels.push(sg.label);
        }

        // Compute hard outer limits from adjacent group dividers and solvent/water guards
        var hiLimit = hiCore + 0.032;
        var loLimit = loCore - 0.032;
        if (i > 0) { hiLimit = Math.min(hiLimit, dividers[i - 1]); }
        if (i < groups.length - 1) { loLimit = Math.max(loLimit, dividers[i]); }

        var nearSolvent = false;
        for (gi = 0; gi < guards.length; gi++) {
            var gd = guards[gi];
            // Check whether any signal in this group is explicitly assigned right on the guard (e.g., OH near H2O)
            var assignedOnGuard = false;
            for (var sIdx = 0; sIdx < grp.length; sIdx++) {
                if (Math.abs(grp[sIdx].center_ppm - gd.ppm) <= gd.half + 0.015) {
                    assignedOnGuard = true;
                    nearSolvent = true;
                }
            }
            if (!assignedOnGuard) {
                if (gd.ppm > hiApex && gd.ppm - gd.half < hiLimit) {
                    // Solvent/water sits just downfield of our group -> stop at valley before it
                    var vSolHi = localMin(hiApex, gd.ppm - 0.008);
                    hiLimit = Math.min(hiLimit, Math.min(gd.ppm - gd.half, vSolHi.ppm));
                    if (gd.ppm - hiApex < 0.08) { nearSolvent = true; }
                }
                if (gd.ppm < loApex && gd.ppm + gd.half > loLimit) {
                    // Solvent/water sits just upfield of our group -> stop at valley before it
                    var vSolLo = localMin(gd.ppm + 0.008, loApex);
                    loLimit = Math.max(loLimit, Math.max(gd.ppm + gd.half, vSolLo.ppm));
                    if (loApex - gd.ppm < 0.08) { nearSolvent = true; }
                }
            }
        }

        // Walk outward starting FROM [loCore, hiCore] (NEVER abort on inner lines of a d/dd/ddd multiplet!)
        var baseThresh = Math.max(3.5 * sigma, 0.015 * maxApex);
        var riseThresh = Math.max(6.0 * sigma, 0.05 * maxApex);

        // Downfield (high-ppm) bracket: keep full core up to hiLimit, then walk outward to baseline foot
        var rHi = Math.min(hiCore, hiLimit);
        if (hiLimit > rHi + 0.002) {
            var iStart = ppmToIdx(rHi), iEnd = ppmToIdx(hiLimit);
            var bestY = y[iStart] - bgMed, bestPpm = rHi, kIdx, curY;
            for (kIdx = iStart; kIdx >= iEnd; kIdx--) {
                curY = y[kIdx] - bgMed;
                if (curY < bestY) { bestY = curY; bestPpm = idxToPpm(kIdx); }
                if (curY <= baseThresh) { bestPpm = idxToPpm(kIdx); break; }
                // Stop if we start climbing an unassigned outside peak (e.g., H2O or grease)
                if (curY > bestY + riseThresh) { break; }
            }
            rHi = bestPpm;
        } else if (hiCore > hiLimit) {
            // Core was capped by a divider or solvent guard: snap to local minimum near the cap
            rHi = hiLimit;
        }

        // Upfield (low-ppm) bracket: keep full core down to loLimit, then walk outward to baseline foot
        var rLo = Math.max(loCore, loLimit);
        if (loLimit < rLo - 0.002) {
            var jStart = ppmToIdx(rLo), jEnd = ppmToIdx(loLimit);
            var bestY2 = y[jStart] - bgMed, bestPpm2 = rLo, kIdx2, curY2;
            for (kIdx2 = jStart; kIdx2 <= jEnd; kIdx2++) {
                curY2 = y[kIdx2] - bgMed;
                if (curY2 < bestY2) { bestY2 = curY2; bestPpm2 = idxToPpm(kIdx2); }
                if (curY2 <= baseThresh) { bestPpm2 = idxToPpm(kIdx2); break; }
                if (curY2 > bestY2 + riseThresh) { break; }
            }
            rLo = bestPpm2;
        } else if (loCore < loLimit) {
            rLo = loLimit;
        }

        if (rHi <= rLo + 0.004) {
            var midFallback = 0.5 * (hiApex + loApex);
            rHi = Math.min(hiLimit, midFallback + 0.010);
            rLo = Math.max(loLimit, midFallback - 0.010);
        }
        if (rHi <= rLo) { continue; }

        var iv = new Integral(spec, new SpectrumRegion(rLo, rHi), false);
        var rawVal = NMRBridge.num(iv.integralValue(1));
        if (rawVal === null || rawVal <= 0) { continue; }

        regions.push({
            iv: iv,
            lo: rLo,
            hi: rHi,
            raw: rawVal,
            exp_h: expH,
            labels: labels,
            n_signals: grp.length,
            has_exch: hasExch,
            near_solvent: nearSolvent
        });
    }

    if (!regions.length) {
        return { norm_mode: "spec_no_valid_regions", audit: [], skipped_absent: skippedAbsent };
    }

    // 4. Multi-anchor robust median normalization (or explicit --ref-ppm/--ref-h)
    var newNorm = null, normNote = "spec_median_anchors";
    if (refPpm !== null && refH !== null && refH > 0) {
        var bIdx = -1, bDist = 1e9, ri;
        for (ri = 0; ri < regions.length; ri++) {
            var rg = regions[ri];
            if (refPpm >= rg.lo && refPpm <= rg.hi) { bIdx = ri; bDist = 0; break; }
            var md = 0.5 * (rg.lo + rg.hi);
            if (Math.abs(md - refPpm) < bDist) { bDist = Math.abs(md - refPpm); bIdx = ri; }
        }
        if (bIdx >= 0 && bDist <= 0.20) {
            newNorm = regions[bIdx].raw / refH;
            normNote = "spec_anchored_at_" + refPpm.toFixed(2) + "ppm=" + refH + "H";
        }
    }
    if (newNorm === null || newNorm <= 0) {
        var downfieldIsoRatios = [], isoRatios = [], cleanRatios = [], allRatios = [];
        for (i = 0; i < regions.length; i++) {
            var rItem = regions[i];
            var ratio = rItem.raw / rItem.exp_h;
            var rMid = 0.5 * (rItem.lo + rItem.hi);
            allRatios.push(ratio);
            if (!rItem.has_exch && !rItem.near_solvent) {
                cleanRatios.push(ratio);
                if (rItem.n_signals === 1) {
                    isoRatios.push(ratio);
                    // Prefer >= 2.6 ppm isolated anchors (free of aliphatic grease/water overlap)
                    if (rMid >= 2.6) { downfieldIsoRatios.push(ratio); }
                }
            }
        }
        if (downfieldIsoRatios.length >= 3) {
            newNorm = NMRBridge.median(downfieldIsoRatios);
            normNote = "spec_median_" + downfieldIsoRatios.length + "_downfield_anchors";
        } else if (isoRatios.length >= 4) {
            // Trim top 25% highest ratios (impurities/water only bias upward, never downward)
            var sortedIso = isoRatios.slice(0).sort(function (a, b) { return a - b; });
            var keepN = Math.max(3, Math.floor(sortedIso.length * 0.75));
            newNorm = NMRBridge.median(sortedIso.slice(0, keepN));
            normNote = "spec_trimmed_median_" + keepN + "_isolated_anchors";
        } else if (isoRatios.length >= 2) {
            newNorm = NMRBridge.median(isoRatios);
            normNote = "spec_median_" + isoRatios.length + "_isolated_anchors";
        } else if (cleanRatios.length >= 1) {
            newNorm = NMRBridge.median(cleanRatios);
            normNote = "spec_median_" + cleanRatios.length + "_clean_anchors";
        } else {
            newNorm = NMRBridge.median(allRatios);
            normNote = "spec_median_all_regions";
        }
    }

    // 5. Apply custom Integrals to spectrum & generate quantitative audit
    var intList = new Integrals();
    intList.normValue = newNorm;
    var audit = [];
    for (i = 0; i < regions.length; i++) {
        var reg = regions[i];
        intList.append(reg.iv);
        var meas = reg.iv.integralValue(newNorm);
        var tol = Math.max(0.25, 0.20 * reg.exp_h);
        var st = "ok";
        if (meas > reg.exp_h + tol) {
            st = reg.near_solvent ? "high_solvent_or_water_overlap" : "high_possible_impurity_or_water";
        } else if (meas < reg.exp_h - tol) {
            st = reg.has_exch ? "low_exchangeable_H" : "low_check_window";
        }
        audit.push({
            hi: Number(reg.hi.toFixed(2)),
            lo: Number(reg.lo.toFixed(2)),
            meas_H: Number(meas.toFixed(2)),
            exp_H: reg.exp_h,
            labels: reg.labels.join("+"),
            status: st
        });
    }
    spec.setIntegrals(intList);
    return { norm_mode: normNote, audit: audit, skipped_absent: skippedAbsent };
};

// =====================================================================
// ACTION 6: analyze1d — SI-ready 1D 1H/13C Peak Picking + 1H Integration
// (Clean SI styling: hidden title & 1D Y-axis, 3/4 13C height, no J-box clutter)
// =====================================================================
NMRBridge.actionAnalyze1D = function (req) {
    var doc = null, locked = false;
    try {
        var t0 = (new Date()).getTime();
        doc = new Document();
        Application.lockDocument(doc);
        locked = true;

        var inputPaths = req.input_paths || [];
        var isMnovaInput = Boolean(req.is_mnova);
        if (!inputPaths.length) { throw new Error("No input_paths provided to analyze1d"); }

        if (isMnovaInput) {
            if (!serialization.open(inputPaths[0], "mnpag")) {
                throw new Error("Failed to open .mnova: " + inputPaths[0]);
            }
        } else {
            for (var fi = 0; fi < inputPaths.length; fi++) {
                if (!serialization.open(inputPaths[fi])) {
                    throw new Error("Failed to import raw NMR file: " + inputPaths[fi]);
                }
            }
        }

        var forceReanalyze = Boolean(req.force_reanalyze);
        var autoRef = (req.auto_ref !== undefined && req.auto_ref !== null) ? Boolean(req.auto_ref) : (!isMnovaInput);
        var autoBaseline = (req.auto_baseline !== undefined && req.auto_baseline !== null) ? Boolean(req.auto_baseline) : (!isMnovaInput);
        var dropArtifacts = (req.drop_artifacts !== undefined) ? Boolean(req.drop_artifacts) : true;
        var dropImpurities = (req.drop_impurities !== undefined && req.drop_impurities !== null) ? Boolean(req.drop_impurities) : true;
        var minRelPeak = (req.min_rel_peak !== undefined && req.min_rel_peak !== null) ? Number(req.min_rel_peak) : 0.015;
        var showMultiplets = Boolean(req.show_multiplets);
        var hideTitle = (req.hide_title !== undefined && req.hide_title !== null) ? Boolean(req.hide_title) : true;
        var hide1DYAxis = (req.hide_1d_yaxis !== undefined && req.hide_1d_yaxis !== null) ? Boolean(req.hide_1d_yaxis) : true;
        var refPpm = (req.ref_ppm !== undefined && req.ref_ppm !== null) ? Number(req.ref_ppm) : null;
        var refH = (req.ref_h !== undefined && req.ref_h !== null) ? Number(req.ref_h) : null;
        var totalH = (req.total_h !== undefined && req.total_h !== null) ? Number(req.total_h) : null;
        var dropTinyIntBelow = (req.min_integral_h !== undefined && req.min_integral_h !== null) ? Number(req.min_integral_h) : 0.25;
        var range1H = req.range_1h || null;
        var range13C = req.range_13c || null;
        var specProtons = (req.spec_protons && req.spec_protons.length) ? req.spec_protons : null;

        var pages = doc.pages();
        var processed = [];
        var processedPages = [];

        for (var p = 0; p < pages.length; p++) {
            var items = pages[p].itemsByName("NMR Spectrum");
            for (var j = 0; j < items.length; j++) {
                var spec = new NMRSpectrum(items[j]);
                if (!spec.isValid() || spec.dimCount !== 1) { continue; }

                var nuc = NMRBridge.text(spec.nucleus(1, false));
                var expType = NMRBridge.text(spec.experimentType);
                if (nuc !== "1H" && nuc !== "13C") { continue; }

                // Capture any existing saved 1H multiplets BEFORE hiding/reanalyzing (for _NMR.txt provenance)
                var savedMults = (nuc === "1H") ? NMRBridge.extractSaved1HMultiplets(spec) : [];

                var existingPeaks = spec.peaks() ? spec.peaks().count : 0;
                var existingInts = spec.integrals() ? spec.integrals().count : 0;
                var useSpecGuided1H = (nuc === "1H") && Boolean(specProtons);
                // If spec is provided and 1H only has a handful of ad-hoc hand-clicked peaks (<50% of spec protons), pick full SI peaks on the new copy
                var incomplete1HPeaks = useSpecGuided1H && existingPeaks > 0 && existingPeaks < Math.max(6, Math.floor(specProtons.length * 0.5));
                var doPeaks = forceReanalyze || (existingPeaks === 0) || incomplete1HPeaks;
                var doAutoInts = (nuc === "1H") && (!useSpecGuided1H) && (forceReanalyze || (existingInts === 0));

                // Clear old peaks/integrals before forced re-analysis to prevent duplicate labels
                if (doPeaks && existingPeaks > 0) {
                    try { spec.setPeaks(new Peaks()); } catch (ecp) {}
                }
                if (doAutoInts && existingInts > 0) {
                    try { spec.setIntegrals(new Integrals()); } catch (eci) {}
                }

                var pr = new NMRProcessing(spec.proc);
                var needProc = false;
                if (autoRef) {
                    pr.setParameter("Ref.ReferenceBySolvent", true);
                    needProc = true;
                }
                if (autoBaseline) {
                    pr.setParameter("BC.Apply", true);
                    if (nuc === "1H") {
                        pr.setParameter("BC.algorithm", "Bernstein");
                        pr.setParameter("BC.PolyOrder", 3);
                    }
                    needProc = true;
                }
                if (doPeaks) {
                    pr.setParameter("PP.Method", "GSD");
                    pr.setParameter("PP.AutoClassify", true);
                    pr.setParameter("PP.Apply", true);
                    needProc = true;
                }
                if (doAutoInts) {
                    pr.setParameter("Integration.Apply", true);
                    needProc = true;
                }
                if (needProc) {
                    spec.process(pr);
                    spec.update();
                }

                // Clean up noisy Artifact / tiny / GSD-shoulder duplicate peaks for crisp SI visual appearance
                var rawPeaks = spec.peaks();
                var maxCompInt = 0, pi, pkObj, pType;
                if (rawPeaks && doPeaks) {
                    var compCandidates = [], nonCompKept = [];
                    for (pi = 0; pi < rawPeaks.count; pi++) {
                        pkObj = new Peak(rawPeaks.at(pi));
                        pType = NMRBridge.peakTypeName(pkObj.type);
                        if (pType === "Compound") {
                            if (pkObj.intensity > maxCompInt) { maxCompInt = pkObj.intensity; }
                            compCandidates.push({ pk: pkObj, delta: pkObj.delta(1), inten: pkObj.intensity });
                        } else {
                            if (dropArtifacts && pType === "Artifact") { continue; }
                            if (dropImpurities && (pType === "Impurity" || pType === "CS_Ref")) { continue; }
                            nonCompKept.push(pkObj);
                        }
                    }
                    // Sort compound peaks tallest-first so apex wins over GSD sub-component shoulders
                    compCandidates.sort(function (a, b) { return b.inten - a.inten; });
                    var keptComp = [];
                    for (pi = 0; pi < compCandidates.length; pi++) {
                        var cand = compCandidates[pi];
                        if (maxCompInt > 0 && cand.inten < maxCompInt * minRelPeak) { continue; }
                        var isDupShoulder = false;
                        for (var ki2 = 0; ki2 < keptComp.length; ki2++) {
                            var prev = keptComp[ki2];
                            var dDiff = Math.abs(cand.delta - prev.delta);
                            if (nuc === "1H") {
                                if (dDiff < 0.003) { isDupShoulder = true; break; }
                            } else {
                                if (dDiff < 0.04 || (dDiff < 0.15 && cand.inten < prev.inten * 0.25)) {
                                    isDupShoulder = true; break;
                                }
                            }
                        }
                        if (!isDupShoulder) { keptComp.push(cand); }
                    }
                    var keptPeaks = new Peaks();
                    for (pi = 0; pi < keptComp.length; pi++) { keptPeaks.append(keptComp[pi].pk); }
                    for (pi = 0; pi < nonCompKept.length; pi++) { keptPeaks.append(nonCompKept[pi]); }
                    spec.setPeaks(keptPeaks);
                }

                // 1H Integration: EITHER spec-guided valley-split mode OR blind Mnova auto-integration
                var normNote = "mnova_default_relative";
                var intAudit = null;
                var skippedAbsent = null;
                var didInts = doAutoInts;
                var solvName = NMRBridge.text(spec.solventName(false));

                if (useSpecGuided1H) {
                    var sgRes = NMRBridge.buildSpecGuidedIntegrals(spec, specProtons, refPpm, refH, solvName);
                    normNote = sgRes.norm_mode;
                    intAudit = sgRes.audit;
                    skippedAbsent = sgRes.skipped_absent;
                    didInts = true;
                } else if (nuc === "1H") {
                    var ints = spec.integrals();
                    if (ints && ints.count > 0) {
                        var newNorm = null;
                        if (refPpm !== null && refH !== null && refH > 0) {
                            var bestIdx = -1, bestDist = 1e9, ii, iv, rLo, rHi, mid;
                            for (ii = 0; ii < ints.count; ii++) {
                                iv = new Integral(ints.at(ii));
                                rLo = Math.min(iv.rangeMin(1), iv.rangeMax(1));
                                rHi = Math.max(iv.rangeMin(1), iv.rangeMax(1));
                                if (refPpm >= rLo && refPpm <= rHi) {
                                    bestIdx = ii; bestDist = 0; break;
                                }
                                mid = 0.5 * (rLo + rHi);
                                if (Math.abs(mid - refPpm) < bestDist) {
                                    bestDist = Math.abs(mid - refPpm); bestIdx = ii;
                                }
                            }
                            if (bestIdx >= 0 && bestDist <= 0.20) {
                                var anchorRaw = (new Integral(ints.at(bestIdx))).integralValue(1);
                                if (anchorRaw > 0) {
                                    newNorm = anchorRaw / refH;
                                    normNote = "anchored_at_" + refPpm.toFixed(2) + "ppm=" + refH + "H";
                                }
                            } else {
                                normNote = "anchor_not_found_kept_default";
                            }
                        } else if (totalH !== null && totalH > 0) {
                            var rawSum = 0, solvRef = NMRBridge.solventRef(solvName, "1H");
                            for (var ti = 0; ti < ints.count; ti++) {
                                var tiv = new Integral(ints.at(ti));
                                var tLo = Math.min(tiv.rangeMin(1), tiv.rangeMax(1));
                                var tHi = Math.max(tiv.rangeMin(1), tiv.rangeMax(1));
                                if (tLo <= 0.05 && tHi >= -0.05) { continue; }
                                if (solvRef !== null && tLo <= solvRef + 0.04 && tHi >= solvRef - 0.04) { continue; }
                                rawSum += tiv.integralValue(1);
                            }
                            if (rawSum > 0) {
                                newNorm = rawSum / totalH;
                                normNote = "scaled_to_total_" + totalH + "H";
                            }
                        }
                        if (newNorm !== null && newNorm > 0) {
                            ints.normValue = newNorm;
                            if (dropTinyIntBelow > 0) {
                                var cleanInts = new Integrals();
                                cleanInts.normValue = newNorm;
                                for (var ci = 0; ci < ints.count; ci++) {
                                    var civ = new Integral(ints.at(ci));
                                    if (civ.integralValue(newNorm) >= dropTinyIntBelow) {
                                        cleanInts.append(civ);
                                    }
                                }
                                spec.setIntegrals(cleanInts);
                            } else {
                                spec.setIntegrals(ints);
                            }
                        }
                    }
                }

                // Publication-clean SI styling (borrowing edit-si best practices)
                if (hideTitle) { try { spec.setProperty("title.visible", false); } catch (et) {} }
                if (hide1DYAxis) { try { spec.setProperty("axes.vertical.visible", false); } catch (ey) {} }
                try { spec.setProperty("peaks.decimals", nuc === "13C" ? 1 : 2); } catch (edp) {}
                try { spec.setProperty("peaks.show", true); } catch (e1) {}
                try { spec.setProperty("integrals.show", nuc === "1H"); } catch (e2) {}
                try { spec.setProperty("multiplets.show", showMultiplets); } catch (e3) {}
                try { spec.setProperty("multiplets.integral.curve.show", showMultiplets); } catch (e4) {}
                try { spec.setProperty("multiplets.integral.label.show", showMultiplets); } catch (e5) {}

                // Compute smart SI ppm window + 13C ~3/4 compound peak height normalization
                var finalPeaks = spec.peaks();
                var compShifts = [], typeCounts = {}, maxComp13CInt = 0;
                if (finalPeaks) {
                    for (pi = 0; pi < finalPeaks.count; pi++) {
                        pkObj = new Peak(finalPeaks.at(pi));
                        pType = NMRBridge.peakTypeName(pkObj.type);
                        typeCounts[pType] = (typeCounts[pType] || 0) + 1;
                        if (pType === "Compound") {
                            var dVal = pkObj.delta(1);
                            compShifts.push(dVal);
                            if (nuc === "13C" && !NMRBridge.isSolvent13CPeak(dVal, solvName) && dVal > 1.0 && pkObj.intensity > maxComp13CInt) {
                                maxComp13CInt = pkObj.intensity;
                            }
                        }
                    }
                }
                var maxCompShift = compShifts.length ? Math.max.apply(null, compShifts) : (nuc === "1H" ? 8.5 : 200.0);
                var zLow, zHigh;
                if (nuc === "1H") {
                    zLow = range1H ? Math.min(range1H[0], range1H[1]) : -0.3;
                    zHigh = range1H ? Math.max(range1H[0], range1H[1]) : Math.max(9.8, Math.ceil((maxCompShift + 0.8) * 2.0) / 2.0 + 0.3);
                } else {
                    zLow = range13C ? Math.min(range13C[0], range13C[1]) : -5.0;
                    zHigh = range13C ? Math.max(range13C[0], range13C[1]) : Math.max(215.0, Math.ceil((maxCompShift + 12.0) / 10.0) * 10.0 + 5.0);
                }
                try { spec.horzZoom(zLow, zHigh); } catch (ez) {}
                if (nuc === "13C" && maxComp13CInt > 0) {
                    try {
                        spec.vertZoom(-maxComp13CInt * 0.08, maxComp13CInt / 0.72);
                    } catch (evc) {
                        try { spec.fitToHighestCompound(); } catch (ef) {}
                    }
                } else {
                    try { spec.fitToHighestCompound(); } catch (ef1) { try { spec.fitToHeight(); } catch (ef2) {} }
                }
                spec.update();

                // Collect compact summary for this 1D spectrum
                var finalInts = spec.integrals();
                var intSummary = [];
                if (nuc === "1H" && finalInts) {
                    var nv = finalInts.normValue;
                    for (var ki = 0; ki < finalInts.count; ki++) {
                        var kiv = new Integral(finalInts.at(ki));
                        intSummary.push([
                            Number(kiv.rangeMax(1).toFixed(2)),
                            Number(kiv.rangeMin(1).toFixed(2)),
                            Number(kiv.integralValue(nv).toFixed(2))
                        ]);
                    }
                }
                compShifts.sort(function (a, b) { return b - a; });
                var roundedShifts = [];
                for (var si = 0; si < compShifts.length; si++) {
                    roundedShifts.push(Number(compShifts[si].toFixed(nuc === "13C" ? 1 : 2)));
                }
                processedPages.push({ idx: p, page: p + 1, nuc: nuc });
                var spEntry = {
                    page: p + 1,
                    title: NMRBridge.text(spec.title),
                    nuc: nuc,
                    exp: expType,
                    mhz: NMRBridge.displayFreq(nuc, NMRBridge.num(spec.frequency(1))),
                    solv: solvName,
                    did_peaks: doPeaks,
                    did_integrals: didInts,
                    norm_mode: nuc === "1H" ? normNote : "n/a",
                    zoom_ppm: [zLow, zHigh],
                    peak_types: typeCounts,
                    compound_peaks_ppm: roundedShifts,
                    integrals_hi_lo_H: intSummary
                };
                if (savedMults.length) { spEntry.saved_multiplets = savedMults; }
                if (intAudit) { spEntry.integral_audit = intAudit; }
                if (skippedAbsent && skippedAbsent.length) { spEntry.skipped_absent_exchangeable = skippedAbsent; }
                processed.push(spEntry);
            }
        }

        doc.update();
        var savedFiles = {};
        if (req.output_mnova) {
            serialization.save(req.output_mnova, "mnova");
            if (!File.exists(req.output_mnova)) {
                throw new Error("Failed to save .mnova copy: " + req.output_mnova);
            }
            savedFiles.mnova = req.output_mnova;
        }
        if (req.output_pdf) {
            serialization.save(req.output_pdf, "pdf");
            if (File.exists(req.output_pdf)) { savedFiles.pdf = req.output_pdf; }
        }
        if (req.output_png_prefix) {
            // Fallback native Mnova PNG export (used only when Python PyMuPDF is unavailable)
            var pngs = [];
            for (var pp = 0; pp < processedPages.length; pp++) {
                var pInfo = processedPages[pp];
                try { doc.setCurPageIndex(pInfo.idx); } catch (epg) {}
                var pngPath = req.output_png_prefix + "_p" + pInfo.page + "_" + pInfo.nuc + ".png";
                serialization.save(pngPath, "png");
                if (File.exists(pngPath)) { pngs.push(pngPath); }
            }
            if (pngs.length) { savedFiles.pngs = pngs; }
        }

        var out = {
            schema: "antigravity-nmr-analyze1d/1.3",
            engine: "mnova14-nogui",
            page_count: pages.length,
            processed_pages: processedPages,
            spectra: processed,
            saved: savedFiles,
            elapsed_ms: (new Date()).getTime() - t0
        };
        NMRBridge.writeUtf8(req.output_json, JSON.stringify(out));
        return { output_json: req.output_json, elapsed_ms: out.elapsed_ms };
    } finally {
        if (doc) { try { doc.destroy(); } catch (ed) {} }
        if (locked) { try { Application.unlockDocument(); } catch (eu) {} }
    }
};

function runBridge(requestFile) {
    var resultFile = String(requestFile) + ".result";
    try {
        var req = JSON.parse(NMRBridge.readUtf8(String(requestFile)));
        var res;
        if (req.action === "summary") {
            res = NMRBridge.actionSummary(req);
        } else if (req.action === "slice2d") {
            res = NMRBridge.actionSlice2D(req);
        } else if (req.action === "probe2d_batch") {
            res = NMRBridge.actionProbe2DBatch(req);
        } else if (req.action === "slice1d") {
            res = NMRBridge.actionSlice1D(req);
        } else if (req.action === "predict") {
            res = NMRBridge.actionPredict(req);
        } else if (req.action === "analyze1d") {
            res = NMRBridge.actionAnalyze1D(req);
        } else {
            throw new Error("Unknown action: " + String(req.action));
        }
        NMRBridge.writeUtf8(resultFile, JSON.stringify({ status: "OK", result: res }));
    } catch (e) {
        NMRBridge.writeUtf8(resultFile, JSON.stringify({ status: "ERROR", error: String(e) }));
    }
}
