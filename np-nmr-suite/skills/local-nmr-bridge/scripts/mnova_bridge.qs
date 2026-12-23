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
NMRBridge.version = "1.8.0";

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
NMRBridge.isDept1D = function (spec) {
    if (!spec || !spec.isValid() || spec.dimCount !== 1) { return false; }
    var et = NMRBridge.text(spec.experimentType).toUpperCase();
    var ps = NMRBridge.text(NMRBridge.safe(function () { return spec.getParam("Pulse Sequence"); }, [], "ps")).toUpperCase();
    var tt = NMRBridge.text(spec.title).toUpperCase();
    return (et.indexOf("DEPT") >= 0 || ps.indexOf("DEPT") >= 0 || tt.indexOf("DEPT") >= 0);
};

NMRBridge.detectSolventOffset = function (spec, nuc, solvName) {
    var ref = NMRBridge.solventRef(solvName, nuc);
    if (ref === null) { return null; }
    var n = NMRBridge.num(spec.count());
    var freq = NMRBridge.num(spec.frequency(1));
    var hz0 = NMRBridge.num(spec.hz());
    var sw = NMRBridge.num(spec.scaleWidth());
    if (!n || n < 32 || !freq || hz0 === null || sw === null) { return null; }

    var ppm0 = (hz0 + sw) / freq;
    var dPpm = (-sw / n) / freq;
    function ppmToIdx(p) {
        var idx = Math.round((p - ppm0) / dPpm);
        return Math.max(0, Math.min(n - 1, idx));
    }
    function idxToPpm(idx) { return ppm0 + idx * dPpm; }

    var bg = [], step = Math.max(1, Math.floor(n / 2048)), k;
    for (k = 0; k < n; k += step) { bg.push(spec.real(k)); }
    var bgMed = NMRBridge.median(bg);
    var sigma = NMRBridge.robustSigma(bg);

    // For 13C, search +/-3.0 ppm to catch heavily unreferenced spectra (e.g. MeOD at 47.60 vs 49.00).
    // For 1H, search tight +/-0.09 ppm first, expanding to +/-0.25 ppm only if nothing is found.
    var halfWin = (nuc === "13C") ? 3.0 : 0.09;
    var i1 = ppmToIdx(ref + halfWin), i2 = ppmToIdx(ref - halfWin);
    var a = Math.min(i1, i2), b = Math.max(i1, i2);
    var maxV = -1e30, maxIdx = a;
    for (k = a; k <= b; k++) {
        var v = spec.real(k) - bgMed;
        if (v > maxV) { maxV = v; maxIdx = k; }
    }
    if (nuc === "1H" && maxV < Math.max(8.0 * sigma, 1e-6)) {
        halfWin = 0.25;
        i1 = ppmToIdx(ref + halfWin); i2 = ppmToIdx(ref - halfWin);
        a = Math.min(i1, i2); b = Math.max(i1, i2);
        maxV = -1e30; maxIdx = a;
        for (k = a; k <= b; k++) {
            var vh = spec.real(k) - bgMed;
            if (vh > maxV) { maxV = vh; maxIdx = k; }
        }
    }
    if (maxV < Math.max(8.0 * sigma, 1e-6)) { return null; }

    var obsCenter = idxToPpm(maxIdx);
    if (nuc === "13C") {
        // Multiplet-aware solvent center: finds the dominant evenly-spaced deuterated solvent multiplet
        // (CDCl3/C6D6/Pyridine triplets J_CD~24-32 Hz; MeOD/DMSO/Acetone/CD3CN septets J_CD~20-22 Hz)
        // while ignoring isolated singlet impurities such as protic MeOH at 48.44 ppm!
        var minSepIdx = Math.max(2, Math.round(0.06 / Math.abs(dPpm)));
        var thresh = Math.max(8.0 * sigma, 0.08 * maxV);
        var peaksFound = [];
        for (k = a + 1; k < b; k++) {
            var vk = spec.real(k) - bgMed;
            if (vk >= thresh && vk >= (spec.real(k - 1) - bgMed) && vk >= (spec.real(k + 1) - bgMed)) {
                if (peaksFound.length && (k - peaksFound[peaksFound.length - 1].idx) < minSepIdx) {
                    if (vk > peaksFound[peaksFound.length - 1].val) {
                        peaksFound[peaksFound.length - 1] = { idx: k, val: vk, ppm: idxToPpm(k) };
                    }
                } else {
                    peaksFound.push({ idx: k, val: vk, ppm: idxToPpm(k) });
                }
            }
        }
        // Sort ascending by ppm for clean arithmetic-progression chain detection
        peaksFound.sort(function (x, y) { return x.ppm - y.ppm; });
        var jMinPpm = 14.0 / freq; // ~0.093 ppm @ 150 MHz
        var jMaxPpm = 38.0 / freq; // ~0.253 ppm @ 150 MHz
        var bestChain = null, bestScore = -1;
        for (var ci = 0; ci < peaksFound.length; ci++) {
            for (var cj = ci + 1; cj < peaksFound.length; cj++) {
                var gap = peaksFound[cj].ppm - peaksFound[ci].ppm;
                if (gap < jMinPpm) { continue; }
                if (gap > jMaxPpm) { break; }
                var chain = [peaksFound[ci], peaksFound[cj]];
                var expectedNext = peaksFound[cj].ppm + gap;
                for (var ck = cj + 1; ck < peaksFound.length; ck++) {
                    var diffNext = peaksFound[ck].ppm - expectedNext;
                    if (Math.abs(diffNext) <= 0.025) {
                        chain.push(peaksFound[ck]);
                        // Refine running average gap
                        gap = (peaksFound[ck].ppm - peaksFound[ci].ppm) / (chain.length - 1);
                        expectedNext = peaksFound[ck].ppm + gap;
                    } else if (diffNext > 0.025) {
                        break;
                    }
                }
                if (chain.length >= 3) {
                    var sumV = 0;
                    for (var cm = 0; cm < chain.length; cm++) { sumV += chain[cm].val; }
                    // Favor longer genuine septets/triplets with high total intensity
                    var sc = sumV * (1.0 + 0.08 * chain.length);
                    if (sc > bestScore) {
                        bestScore = sc;
                        bestChain = chain;
                    }
                }
            }
        }
        if (bestChain && bestChain.length >= 3) {
            var pArr = [];
            for (k = 0; k < bestChain.length; k++) { pArr.push(bestChain[k].ppm); }
            obsCenter = NMRBridge.median(pArr);
        } else {
            // Fallback for single-line / noisy 13C solvent: tallest peak within narrower +/-1.5 ppm
            var fb1 = ppmToIdx(ref + 1.5), fb2 = ppmToIdx(ref - 1.5);
            var fa = Math.min(fb1, fb2), fb = Math.max(fb1, fb2);
            var fMax = -1e30, fIdx = fa;
            for (k = fa; k <= fb; k++) {
                var vf = spec.real(k) - bgMed;
                if (vf > fMax) { fMax = vf; fIdx = k; }
            }
            if (fMax >= Math.max(8.0 * sigma, 1e-6)) {
                obsCenter = idxToPpm(fIdx);
            }
        }
    }
    return {
        expected: ref,
        observed: Number(obsCenter.toFixed(4)),
        offset: Number((obsCenter - ref).toFixed(4))
    };
};

NMRBridge.isTmsCalibrated = function (spec, nuc) {
    var n = NMRBridge.num(spec.count());
    var freq = NMRBridge.num(spec.frequency(1));
    var hz0 = NMRBridge.num(spec.hz());
    var sw = NMRBridge.num(spec.scaleWidth());
    if (!n || n < 32 || !freq || hz0 === null || sw === null) { return false; }
    var ppm0 = (hz0 + sw) / freq;
    var dPpm = (-sw / n) / freq;
    function ppmToIdx(p) {
        var idx = Math.round((p - ppm0) / dPpm);
        return Math.max(0, Math.min(n - 1, idx));
    }
    function idxToPpm(idx) { return ppm0 + idx * dPpm; }
    var bg = [], step = Math.max(1, Math.floor(n / 2048)), k;
    for (k = 0; k < n; k += step) { bg.push(spec.real(k)); }
    var bgMed = NMRBridge.median(bg);
    var sigma = NMRBridge.robustSigma(bg);
    var halfWin = (nuc === "13C") ? 0.6 : 0.08;
    var okTol = (nuc === "13C") ? 0.025 : 0.005;
    var i1 = ppmToIdx(halfWin), i2 = ppmToIdx(-halfWin);
    var a = Math.min(i1, i2), b = Math.max(i1, i2);
    var maxV = -1e30, maxIdx = a;
    for (k = a; k <= b; k++) {
        var v = spec.real(k) - bgMed;
        if (v > maxV) { maxV = v; maxIdx = k; }
    }
    if (maxV < Math.max(15.0 * sigma, 1e-6)) { return false; }
    return Math.abs(idxToPpm(maxIdx)) <= okTol;
};

NMRBridge.specPrefersSolventRef = function (spec, nuc, solvName, solvOffset, specItems) {
    if (!specItems || !specItems.length || !isFinite(solvOffset)) { return false; }
    var n = NMRBridge.num(spec.count());
    var freq = NMRBridge.num(spec.frequency(1));
    var hz0 = NMRBridge.num(spec.hz());
    var sw = NMRBridge.num(spec.scaleWidth());
    if (!n || n < 64 || !freq || hz0 === null || sw === null) { return false; }
    var ppm0 = (hz0 + sw) / freq;
    var dPpm = (-sw / n) / freq;
    function ppmToIdx(p) {
        var idx = Math.round((p - ppm0) / dPpm);
        return Math.max(0, Math.min(n - 1, idx));
    }
    function idxToPpm(idx) { return ppm0 + idx * dPpm; }
    var bg = [], step = Math.max(1, Math.floor(n / 2048)), k;
    for (k = 0; k < n; k += step) { bg.push(spec.real(k)); }
    var bgMed = NMRBridge.median(bg);
    var sigma = NMRBridge.robustSigma(bg);
    var win = Math.abs(solvOffset) + ((nuc === "13C") ? 0.25 : 0.025);
    var errsBefore = [], errsAfter = [], si, target;
    for (si = 0; si < specItems.length; si++) {
        var it = specItems[si];
        target = (nuc === "13C")
            ? ((typeof it === "number") ? it : NMRBridge.num(it.dC))
            : NMRBridge.num(it.ppm);
        if (target === null || !isFinite(target)) { continue; }
        if (nuc === "13C" && NMRBridge.isSolvent13CPeak(target, solvName)) { continue; }
        if (nuc === "1H" && (it.exchangeable || Math.abs(target - (NMRBridge.solventRef(solvName, "1H") || -999)) < 0.08)) { continue; }
        var i1 = ppmToIdx(target + win), i2 = ppmToIdx(target - win);
        var a = Math.min(i1, i2), b = Math.max(i1, i2);
        var maxV = -1e30, maxIdx = a;
        for (k = a; k <= b; k++) {
            var v = spec.real(k) - bgMed;
            if (v > maxV) { maxV = v; maxIdx = k; }
        }
        if (maxV < Math.max(6.0 * sigma, 1e-6)) { continue; }
        var obsPpm = idxToPpm(maxIdx);
        errsBefore.push(Math.abs(obsPpm - target));
        errsAfter.push(Math.abs((obsPpm - solvOffset) - target));
    }
    var minHits = (nuc === "13C") ? 5 : 4;
    if (errsBefore.length < minHits) { return false; }
    var medBefore = NMRBridge.median(errsBefore);
    var medAfter = NMRBridge.median(errsAfter);
    if (nuc === "13C") {
        return (medAfter <= 0.07) && (medBefore >= medAfter + 0.06);
    }
    return (medAfter <= 0.012) && (medBefore >= medAfter + 0.010);
};

NMRBridge.measure13CStats = function (spec, solvName) {
    var n = NMRBridge.num(spec.count());
    var freq = NMRBridge.num(spec.frequency(1));
    var hz0 = NMRBridge.num(spec.hz());
    var sw = NMRBridge.num(spec.scaleWidth());
    if (!n || n < 64 || !freq || hz0 === null || sw === null) { return null; }
    var ppm0 = (hz0 + sw) / freq;
    var dPpm = (-sw / n) / freq;
    function ppmToIdx(p) {
        var idx = Math.round((p - ppm0) / dPpm);
        return Math.max(0, Math.min(n - 1, idx));
    }
    function idxToPpm(idx) { return ppm0 + idx * dPpm; }

    var bg = [], step = Math.max(1, Math.floor(n / 2048)), k;
    for (k = 0; k < n; k += step) {
        var pVal = idxToPpm(k);
        if (pVal < 2.0 || pVal > 215.0 || NMRBridge.isSolvent13CPeak(pVal, solvName)) { continue; }
        bg.push(spec.real(k));
    }
    if (bg.length < 32) {
        for (k = 0; k < n; k += step) { bg.push(spec.real(k)); }
    }
    var med = NMRBridge.median(bg);
    var sigma = NMRBridge.robustSigma(bg);

    function regMed(lo, hi) {
        var a = Math.min(ppmToIdx(hi), ppmToIdx(lo)), b = Math.max(ppmToIdx(hi), ppmToIdx(lo));
        if (b - a < 16) { return med; }
        var arr = [], st = Math.max(1, Math.floor((b - a) / 300)), j;
        for (j = a; j <= b; j += st) { arr.push(spec.real(j)); }
        return NMRBridge.median(arr);
    }
    var rMeds = [regMed(160, 190), regMed(115, 155), regMed(50, 70), regMed(5, 20)];
    var drift = Math.max.apply(null, rMeds) - Math.min.apply(null, rMeds);
    return { med: med, sigma: sigma, drift: drift };
};

NMRBridge.isSolvent13CPeak = function (delta, solv) {
    var s = NMRBridge.text(solv).toLowerCase().replace(/[^a-z0-9]/g, "");
    if (s.indexOf("cdcl3") >= 0 || s.indexOf("chloroform") >= 0) { return delta >= 76.55 && delta <= 77.75; }
    if (s.indexOf("meod") >= 0 || s.indexOf("cd3od") >= 0 || s.indexOf("methanol") >= 0) { return delta >= 47.5 && delta <= 50.5; }
    if (s.indexOf("dmso") >= 0) { return delta >= 38.5 && delta <= 40.6; }
    if (s.indexOf("acetone") >= 0) { return (delta >= 28.8 && delta <= 30.8) || (delta >= 205.0 && delta <= 207.5); }
    if (s.indexOf("cd3cn") >= 0 || s.indexOf("mecn") >= 0) { return (delta >= 0.3 && delta <= 2.3) || (delta >= 117.0 && delta <= 119.5); }
    if (s.indexOf("c6d6") >= 0 || s.indexOf("benzene") >= 0) { return delta >= 127.0 && delta <= 129.2; }
    if (s.indexOf("pyridine") >= 0) { return (delta >= 122.0 && delta <= 125.0) || (delta >= 134.0 && delta <= 137.0) || (delta >= 149.0 && delta <= 152.0); }
    return false;
};

NMRBridge.solvent1HGuards = function (solv) {
    // Residual solvent + TMS + aliphatic grease exclusions (never integrate across these unless a signal sits directly on them)
    var guards = [{ name: "TMS", ppm: 0.0, half: 0.035, hard: true, is_solv: true }];
    var s = NMRBridge.text(solv).toLowerCase().replace(/[^a-z0-9]/g, "");
    if (s.indexOf("cdcl3") >= 0 || s.indexOf("chloroform") >= 0) {
        guards.push({ name: "CDCl3", ppm: 7.26, half: 0.035, hard: true, is_solv: true });
        guards.push({ name: "H2O", ppm: 1.56, half: 0.025, hard: false, is_solv: true });
        guards.push({ name: "Grease_CH2", ppm: 1.255, half: 0.015, hard: false, is_solv: false });
        guards.push({ name: "Grease_CH3", ppm: 0.880, half: 0.015, hard: false, is_solv: false });
    } else if (s.indexOf("meod") >= 0 || s.indexOf("cd3od") >= 0 || s.indexOf("methanol") >= 0) {
        guards.push({ name: "CD3OD", ppm: 3.31, half: 0.035, hard: true, is_solv: true });
        guards.push({ name: "H2O", ppm: 4.87, half: 0.060, hard: false, is_solv: true });
        guards.push({ name: "Grease_CH2", ppm: 1.29, half: 0.015, hard: false, is_solv: false });
    } else if (s.indexOf("dmso") >= 0) {
        guards.push({ name: "DMSO", ppm: 2.50, half: 0.035, hard: true, is_solv: true });
        guards.push({ name: "H2O", ppm: 3.33, half: 0.050, hard: false, is_solv: true });
        guards.push({ name: "Grease_CH2", ppm: 1.24, half: 0.015, hard: false, is_solv: false });
    } else if (s.indexOf("acetone") >= 0) {
        guards.push({ name: "Acetone", ppm: 2.05, half: 0.035, hard: true, is_solv: true });
        guards.push({ name: "H2O", ppm: 2.84, half: 0.040, hard: false, is_solv: true });
        guards.push({ name: "Grease_CH2", ppm: 1.29, half: 0.015, hard: false, is_solv: false });
    } else if (s.indexOf("cd3cn") >= 0 || s.indexOf("mecn") >= 0) {
        guards.push({ name: "CD3CN", ppm: 1.94, half: 0.035, hard: true, is_solv: true });
        guards.push({ name: "H2O", ppm: 2.13, half: 0.040, hard: false, is_solv: true });
        guards.push({ name: "Grease_CH2", ppm: 1.27, half: 0.015, hard: false, is_solv: false });
    } else if (s.indexOf("c6d6") >= 0 || s.indexOf("benzene") >= 0) {
        guards.push({ name: "C6D6", ppm: 7.16, half: 0.035, hard: true, is_solv: true });
        guards.push({ name: "Grease_CH2", ppm: 1.26, half: 0.015, hard: false, is_solv: false });
    } else if (s.indexOf("pyridine") >= 0) {
        guards.push({ name: "Pyr", ppm: 8.74, half: 0.04, hard: true, is_solv: true });
        guards.push({ name: "Pyr", ppm: 7.58, half: 0.04, hard: true, is_solv: true });
        guards.push({ name: "Pyr", ppm: 7.22, half: 0.04, hard: true, is_solv: true });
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

NMRBridge.buildSpecGuidedIntegrals = function (spec, specProtons, refPpm, refH, solvName, overrides1H) {
    var n = NMRBridge.num(spec.count());
    var freq = NMRBridge.num(spec.frequency(1));
    var hz0 = NMRBridge.num(spec.hz());
    var sw = NMRBridge.num(spec.scaleWidth());
    if (!n || n < 16 || !freq || hz0 === null || sw === null) {
        throw new Error("1D 1H trace unavailable for spec-guided integration");
    }
    var ppm0 = (hz0 + sw) / freq;
    var dPpm = (-sw / n) / freq; // negative: index increases as ppm decreases
    var absStep = Math.abs(dPpm);

    function ppmToIdx(p) {
        var idx = Math.round((p - ppm0) / dPpm);
        if (idx < 0) { idx = 0; }
        if (idx >= n) { idx = n - 1; }
        return idx;
    }
    function idxToPpm(idx) { return ppm0 + idx * dPpm; }

    // Cache full 1D real array once for ultra-fast multiplet/valley/foot analysis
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
    function measureFWHM(apexIdx, apexVal, maxCapPpm) {
        if (apexVal <= 4.0 * sigma) { return 0.003; }
        var halfH = bgMed + 0.5 * apexVal;
        var maxPts = Math.max(2, Math.round(maxCapPpm / Math.max(absStep, 1e-6)));
        var lIdx = apexIdx, rIdx = apexIdx;
        while (lIdx > 0 && (apexIdx - lIdx) < maxPts && y[lIdx] > halfH) { lIdx--; }
        while (rIdx < n - 1 && (rIdx - apexIdx) < maxPts && y[rIdx] > halfH) { rIdx++; }
        var w = Math.abs(idxToPpm(lIdx) - idxToPpm(rIdx));
        return Math.max(0.0012, Math.min(maxCapPpm, w));
    }
    function matchMultipletCenter(specCenter, probeLo, probeHi, multLetters, totalJPpm) {
        var jHalf = 0.5 * totalJPpm;
        var cLo = specCenter - probeLo;
        var cHi = specCenter + probeHi;
        var bestC = specCenter, bestScore = -1, bestDist = 1e9;
        var stepC = 0.0005;
        for (var c = cLo; c <= cHi + 1e-7; c += stepC) {
            var sc = 0;
            if (multLetters === "d") {
                sc = Math.min(localMax(c + jHalf - 0.0020, c + jHalf + 0.0020).val,
                              localMax(c - jHalf - 0.0020, c - jHalf + 0.0020).val);
            } else if (multLetters === "t") {
                var cMid = localMax(c - 0.0020, c + 0.0020).val;
                var cOut = Math.min(localMax(c + jHalf - 0.0025, c + jHalf + 0.0025).val,
                                    localMax(c - jHalf - 0.0025, c - jHalf + 0.0025).val);
                sc = 0.45 * cMid + 0.55 * cOut;
            } else if (multLetters === "q") {
                var jInner = jHalf / 3.0;
                sc = Math.min(localMax(c + jInner - 0.0020, c + jInner + 0.0020).val,
                              localMax(c - jInner - 0.0020, c - jInner + 0.0020).val);
            } else {
                sc = Math.min(localMax(c + jHalf - 0.0030, c + jHalf + 0.0030).val,
                              localMax(c - jHalf - 0.0030, c - jHalf + 0.0030).val);
            }
            var dist = Math.abs(c - specCenter);
            if (sc > bestScore + 1e-6 || (Math.abs(sc - bestScore) <= 1e-6 && dist < bestDist)) {
                bestScore = sc; bestC = c; bestDist = dist;
            }
        }
        return (bestScore >= 3.0 * sigma) ? bestC : specCenter;
    }

    // 1. Sort spec protons descending by center_ppm & compute neighbor-safe rigid multiplet cores
    //    (NEVER lets a broad/weak peak grab a taller neighbor, and NEVER splits a d/t/q/dd multiplet in half!)
    var sorted = specProtons.slice(0);
    sorted.sort(function (a, b) { return b.center_ppm - a.center_ppm; });

    var present = [], skippedAbsent = [];
    for (i = 0; i < sorted.length; i++) {
        var s = sorted[i];
        var mKind = s.mult_kind || "m";
        var mLetters = s.mult_letters || "";
        var totalJPpm = Number(s.total_j_ppm || 0);
        var hasExpRange = Boolean(s.has_explicit_range);

        // Compute neighbor-bounded safe probe window (never cross into adjacent assigned proton!)
        var gapHi = (i > 0) ? Math.max(0, sorted[i - 1].center_ppm - s.center_ppm) : 1.0;
        var gapLo = (i < sorted.length - 1) ? Math.max(0, s.center_ppm - sorted[i + 1].center_ppm) : 1.0;
        var baseCap = (gapHi > 0.06 && gapLo > 0.06) ? 0.022 : 0.015;
        var probeHi = Math.min(baseCap, Math.max(0.004, gapHi * 0.45));
        var probeLo = Math.min(baseCap, Math.max(0.004, gapLo * 0.45));

        var effCenter = s.center_ppm;
        var coreHi, coreLo, maxWalk, isSharp = false;
        var mx = localMax(s.center_ppm - probeLo, s.center_ppm + probeHi);

        if (mKind === "j_mult" && totalJPpm > 0.0025) {
            var jHalf = 0.5 * totalJPpm;
            // For J-resolved multiplets, probe covers up to ±(jHalf + 0.005) to measure true multiplet peak height
            var mMax = localMax(s.center_ppm - Math.max(probeLo, jHalf + 0.005),
                                s.center_ppm + Math.max(probeHi, jHalf + 0.005));
            mx = mMax;
            effCenter = matchMultipletCenter(s.center_ppm, Math.min(probeLo, 0.016), Math.min(probeHi, 0.016), mLetters, totalJPpm);
            var padJ = (mLetters === "d") ? 0.0042 : 0.0048;
            coreHi = effCenter + jHalf + padJ;
            coreLo = effCenter - jHalf - padJ;
            maxWalk = Math.max(0.007, Math.min(0.014, jHalf * 0.65 + 0.004));
            isSharp = (mLetters === "d" || mLetters === "t" || mLetters === "q" || mLetters === "dd");
        } else if (mKind === "s") {
            if (mx.val > 4.0 * sigma) { effCenter = mx.ppm; }
            var fwhmS = measureFWHM(mx.idx, mx.val, 0.010);
            var rigS = Math.max(0.0045, Math.min(0.0085, 2.2 * fwhmS));
            coreHi = effCenter + rigS;
            coreLo = effCenter - rigS;
            maxWalk = Math.max(0.0065, Math.min(0.012, 4.2 * fwhmS));
            isSharp = true;
        } else if (mKind === "br_s") {
            if (mx.val > 4.0 * sigma) { effCenter = mx.ppm; }
            var fwhmB = measureFWHM(mx.idx, mx.val, 0.032);
            // For exchangeable broad OH/NH peaks, cap core half-width tightly when neighbors sit within 0.09 ppm
            // so a wide broad OH skirt never bridges two separate CH/CH2 multiplets!
            var capRigB = (s.exchangeable && (gapHi < 0.09 || gapLo < 0.09)) ? 0.016 : 0.025;
            var rigB = Math.max(0.010, Math.min(capRigB, 1.8 * fwhmB));
            coreHi = effCenter + rigB;
            coreLo = effCenter - rigB;
            maxWalk = Math.max(0.012, Math.min(0.024, 2.8 * fwhmB));
            isSharp = false;
        } else {
            var rigM = hasExpRange ? Math.max(0.010, s.half_span_ppm) : Math.max(0.011, Math.min(0.018, s.half_span_ppm));
            coreHi = s.center_ppm + rigM;
            coreLo = s.center_ppm - rigM;
            maxWalk = 0.022;
            isSharp = false;
        }

        if (s.exchangeable && mx.val < Math.max(4.0 * sigma, 1e-6)) {
            skippedAbsent.push(s.label + "@" + s.center_ppm.toFixed(2));
            continue;
        }
        present.push({
            label: s.label,
            pos: s.pos,
            ctype: s.ctype,
            center_ppm: effCenter,
            spec_center_ppm: s.center_ppm,
            mult_kind: mKind,
            core_hi: coreHi,
            core_lo: coreLo,
            max_walk: maxWalk,
            is_sharp: isSharp,
            expected_h: s.expected_h,
            exchangeable: Boolean(s.exchangeable),
            overlapped_hint: Boolean(s.overlapped_hint),
            apex_ppm: mx.ppm,
            apex_val: Math.max(mx.val, 0)
        });
    }
    if (!present.length) {
        return { norm_mode: "spec_no_signals_found", audit: [], skipped_absent: skippedAbsent, skipped_water_buried: [] };
    }

    // Re-sort by effective locked center descending after snapping
    present.sort(function (a, b) { return b.center_ppm - a.center_ppm; });

    // 2. Rigid-core-protected split vs merge:
    //    - If two rigid multiplet cores touch/overlap (extGap <= 0), MERGE atomically (NEVER chop a doublet/methyl in half!)
    //    - If cores are separated by a narrow gap (0 < extGap < 0.025), check the valley STRICTLY OUTSIDE both cores.
    //    - Anti-bridging guard: a short broad exchangeable OH/NH (br_s) sitting between two separate CH/CH2 signals
    //      must NOT act as glue to merge them unless there is no valley at all (>85% of OH height AND >30% of CH height)!
    var groups = [[present[0]]];
    var grpBounds = [{ hi: present[0].core_hi, lo: present[0].core_lo, minApex: present[0].apex_val, maxApex: present[0].apex_val }];
    for (i = 1; i < present.length; i++) {
        var cur = present[i];
        var lastIdx = groups.length - 1;
        var gb = grpBounds[lastIdx];
        var extGap = gb.lo - cur.core_hi;
        var prevMem = groups[lastIdx][groups[lastIdx].length - 1];
        var prevIsBroadExch = Boolean(prevMem.exchangeable && prevMem.mult_kind === "br_s");
        var curIsBroadExch = Boolean(cur.exchangeable && cur.mult_kind === "br_s");
        var isBroadExchBoundary = (prevIsBroadExch !== curIsBroadExch);

        var shouldMerge = false;
        if (extGap <= 0.0005) {
            shouldMerge = true;
        } else if (extGap < 0.030) {
            var valObj = localMin(cur.core_hi, gb.lo);
            if (isBroadExchBoundary) {
                var exchApex = curIsBroadExch ? cur.apex_val : prevMem.apex_val;
                var nonExchApex = curIsBroadExch ? gb.maxApex : cur.apex_val;
                var rExch = exchApex > 0 ? (valObj.val / exchApex) : 1.0;
                var rNon = nonExchApex > 0 ? (valObj.val / nonExchApex) : 1.0;
                // Only merge broad OH/NH with an adjacent CH/CH2 if the valley is essentially flat (>85% OH AND >30% CH)
                if (rExch > 0.85 && rNon > 0.30) { shouldMerge = true; }
            } else if (extGap < 0.025) {
                var refApex = Math.min(gb.minApex, cur.apex_val);
                var vRatio = refApex > 0 ? (valObj.val / refApex) : 1.0;
                // Merge only if valley stays above 30% of the smaller neighbor apex (true overlap)
                if (vRatio > 0.30) { shouldMerge = true; }
            }
        }
        if (shouldMerge) {
            groups[lastIdx].push(cur);
            gb.hi = Math.max(gb.hi, cur.core_hi);
            gb.lo = Math.min(gb.lo, cur.core_lo);
            gb.minApex = Math.min(gb.minApex, cur.apex_val);
            gb.maxApex = Math.max(gb.maxApex, cur.apex_val);
        } else {
            groups.push([cur]);
            grpBounds.push({ hi: cur.core_hi, lo: cur.core_lo, minApex: cur.apex_val, maxApex: cur.apex_val });
        }
    }

    // Precompute hard valley dividers STRICTLY OUTSIDE adjacent groups' rigid cores
    var dividers = [];
    for (i = 0; i < groups.length - 1; i++) {
        var hiEdge = grpBounds[i].lo;     // lower-ppm rigid edge of downfield group
        var loEdge = grpBounds[i + 1].hi; // higher-ppm rigid edge of upfield group
        if (hiEdge > loEdge + 0.0005) {
            var midMin = localMin(loEdge, hiEdge);
            dividers.push(midMin.ppm);
        } else {
            dividers.push(0.5 * (hiEdge + loEdge));
        }
    }

    var guards = NMRBridge.solvent1HGuards(solvName);

    // Detect solvent water band & dominant water peak up front so adjacent compound brackets hug tight on the water-facing side
    var waterBand = null;
    var solvLow = NMRBridge.text(solvName).toLowerCase().replace(/[^a-z0-9]/g, "");
    if (solvLow.indexOf("cdcl3") >= 0 || solvLow.indexOf("chloroform") >= 0) {
        waterBand = [1.48, 1.74];
    } else if (solvLow.indexOf("dmso") >= 0) {
        waterBand = [3.20, 3.50];
    } else if (solvLow.indexOf("meod") >= 0 || solvLow.indexOf("cd3od") >= 0 || solvLow.indexOf("methanol") >= 0) {
        waterBand = [4.74, 5.05];
    } else if (solvLow.indexOf("acetone") >= 0) {
        waterBand = [2.74, 2.96];
    } else if (solvLow.indexOf("cd3cn") >= 0 || solvLow.indexOf("mecn") >= 0) {
        waterBand = [2.04, 2.26];
    }
    var waterPeak = waterBand ? localMax(waterBand[0], waterBand[1]) : null;
    var hasGiantWater = Boolean(waterPeak && waterPeak.val > 18.0 * sigma);

    // 3. Refine exact left/right integration brackets for each group (with grease guard + water-skirt tightening!)
    var regions = [];
    for (i = 0; i < groups.length; i++) {
        var grp = groups[i], gi;
        var hiCore = grpBounds[i].hi;
        var loCore = grpBounds[i].lo;
        var maxApex = 0, hiApex = -1e9, loApex = 1e9, grpMaxWalk = 0.008;
        var expH = 0, hasExch = false, allSharp = true, allSinglet = true, labels = [];
        for (gi = 0; gi < grp.length; gi++) {
            var sg = grp[gi];
            if (sg.apex_ppm > hiApex) { hiApex = sg.apex_ppm; }
            if (sg.apex_ppm < loApex) { loApex = sg.apex_ppm; }
            if (sg.apex_val > maxApex) { maxApex = sg.apex_val; }
            if (sg.max_walk > grpMaxWalk) { grpMaxWalk = sg.max_walk; }
            if (!sg.is_sharp) { allSharp = false; }
            if (sg.mult_kind !== "s" && sg.mult_kind !== "br_s") { allSinglet = false; }
            expH += sg.expected_h;
            if (sg.exchangeable) { hasExch = true; }
            labels.push(sg.label);
        }

        // Compute hard outer limits from shape-aware maxWalk, adjacent group dividers, water skirt, and solvent/grease guards
        var hiWalk = grpMaxWalk;
        var loWalk = grpMaxWalk;
        if (hasGiantWater) {
            var wPpm = waterPeak.ppm;
            // If giant water peak sits closely downfield or upfield, hug tight on the water-facing side (avoid scooping broad H2O tail!)
            if (wPpm > hiCore && (wPpm - hiCore) < 0.22) {
                hiWalk = Math.min(hiWalk, 0.006);
            }
            if (wPpm < loCore && (loCore - wPpm) < 0.22) {
                loWalk = Math.min(loWalk, 0.006);
            }
        }
        var hiLimit = hiCore + hiWalk;
        var loLimit = loCore - loWalk;
        if (i > 0) { hiLimit = Math.min(hiLimit, dividers[i - 1]); }
        if (i < groups.length - 1) { loLimit = Math.max(loLimit, dividers[i]); }

        var nearSolvent = false;
        for (gi = 0; gi < guards.length; gi++) {
            var gd = guards[gi];
            var assignedOnGuard = false;
            for (var sIdx = 0; sIdx < grp.length; sIdx++) {
                if (Math.abs(grp[sIdx].center_ppm - gd.ppm) <= gd.half + 0.015) {
                    assignedOnGuard = true;
                    if (gd.is_solv) { nearSolvent = true; }
                }
            }
            if (!assignedOnGuard) {
                if (gd.ppm > hiCore && gd.ppm - gd.half < hiLimit) {
                    var vSolHi = localMin(hiCore, gd.ppm - 0.006);
                    hiLimit = Math.min(hiLimit, Math.min(gd.ppm - gd.half, vSolHi.ppm));
                    if (gd.is_solv && (gd.ppm - hiCore < 0.08)) { nearSolvent = true; }
                }
                if (gd.ppm < loCore && gd.ppm + gd.half > loLimit) {
                    var vSolLo = localMin(gd.ppm + 0.006, loCore);
                    loLimit = Math.max(loLimit, Math.max(gd.ppm + gd.half, vSolLo.ppm));
                    if (gd.is_solv && (loCore - gd.ppm < 0.08)) { nearSolvent = true; }
                }
            }
        }

        // Sensitive outward walk from rigid core [loCore, hiCore] to baseline foot:
        //   - Sharp singlets/doublets (allSharp): strict 1.2% rise-stop immediately brakes before adjacent grease/impurity!
        //   - Unresolved broad multiplets ('m'): allow crossing shorter own outer multiplet lines (<45% maxApex across narrow <=0.0045 ppm dip),
        //     but brake dead if climbing an equal/taller neighbor or impurity (>=45% maxApex)!
        var hasUnresolvedM = false;
        for (gi = 0; gi < grp.length; gi++) {
            if (grp[gi].mult_kind === "m") { hasUnresolvedM = true; break; }
        }
        var baseThresh = Math.max(3.0 * sigma, 0.008 * maxApex);
        var riseThresh = allSharp
            ? Math.max(3.5 * sigma, 0.012 * maxApex)
            : (hasUnresolvedM ? Math.max(6.0 * sigma, 0.95 * maxApex) : Math.max(5.0 * sigma, 0.028 * maxApex));

        // Downfield (high-ppm) bracket
        var flatNeedPts = hasUnresolvedM ? Math.max(3, Math.round(0.0065 / Math.max(absStep, 1e-6))) : 1;
        var rHi = Math.min(hiCore, hiLimit);
        if (hiLimit > rHi + 0.001) {
            var iStart = ppmToIdx(rHi), iEnd = ppmToIdx(hiLimit);
            var bestY = y[iStart] - bgMed, bestPpm = rHi, kIdx, curY, flatCnt = 0;
            for (kIdx = iStart; kIdx >= iEnd; kIdx--) {
                curY = y[kIdx] - bgMed;
                if (curY < bestY) { bestY = curY; bestPpm = idxToPpm(kIdx); }
                if (curY > bestY + riseThresh) { break; }
                if (curY <= baseThresh) {
                    flatCnt++;
                    if (flatCnt === 1) { bestPpm = idxToPpm(kIdx); }
                    if (flatCnt >= flatNeedPts) { break; }
                } else {
                    flatCnt = 0;
                    if (hasUnresolvedM && curY <= 0.85 * maxApex) { bestPpm = idxToPpm(kIdx); }
                }
            }
            rHi = bestPpm;
        } else if (hiCore > hiLimit) {
            rHi = hiLimit;
        }

        // Upfield (low-ppm) bracket
        var rLo = Math.max(loCore, loLimit);
        if (loLimit < rLo - 0.001) {
            var jStart = ppmToIdx(rLo), jEnd = ppmToIdx(loLimit);
            var bestY2 = y[jStart] - bgMed, bestPpm2 = rLo, kIdx2, curY2, flatCnt2 = 0;
            for (kIdx2 = jStart; kIdx2 <= jEnd; kIdx2++) {
                curY2 = y[kIdx2] - bgMed;
                if (curY2 < bestY2) { bestY2 = curY2; bestPpm2 = idxToPpm(kIdx2); }
                if (curY2 > bestY2 + riseThresh) { break; }
                if (curY2 <= baseThresh) {
                    flatCnt2++;
                    if (flatCnt2 === 1) { bestPpm2 = idxToPpm(kIdx2); }
                    if (flatCnt2 >= flatNeedPts) { break; }
                } else {
                    flatCnt2 = 0;
                    if (hasUnresolvedM && curY2 <= 0.85 * maxApex) { bestPpm2 = idxToPpm(kIdx2); }
                }
            }
            rLo = bestPpm2;
        } else if (loCore < loLimit) {
            rLo = loLimit;
        }

        if (rHi <= rLo + 0.003) {
            var midFallback = 0.5 * (hiCore + loCore);
            rHi = Math.min(hiLimit, midFallback + 0.007);
            rLo = Math.max(loLimit, midFallback - 0.007);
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
            near_solvent: nearSolvent,
            is_singlet_only: (grp.length === 1 && allSinglet),
            is_override: false
        });
    }

    // 3b. Apply optional Scheme-B user/spec integral_overrides_1h (lock exact [hi, lo] or skip specific regions)
    if (overrides1H && overrides1H.length) {
        for (var oi = 0; oi < overrides1H.length; oi++) {
            var ov = overrides1H[oi];
            var ovHi = NMRBridge.num(ov.hi), ovLo = NMRBridge.num(ov.lo);
            if (ovHi === null || ovLo === null) { continue; }
            if (ovHi < ovLo) { var tmpO = ovHi; ovHi = ovLo; ovLo = tmpO; }
            // Remove any auto region whose midpoint falls inside [ovLo, ovHi]
            var filtered = [];
            for (var ri2 = 0; ri2 < regions.length; ri2++) {
                var rMid2 = 0.5 * (regions[ri2].lo + regions[ri2].hi);
                if (rMid2 >= ovLo && rMid2 <= ovHi) { continue; }
                filtered.push(regions[ri2]);
            }
            regions = filtered;
            if (ov.skip) { continue; }
            var ovIv = new Integral(spec, new SpectrumRegion(ovLo, ovHi), false);
            var ovRaw = NMRBridge.num(ovIv.integralValue(1));
            if (ovRaw !== null && ovRaw > 0) {
                regions.push({
                    iv: ovIv,
                    lo: ovLo,
                    hi: ovHi,
                    raw: ovRaw,
                    exp_h: NMRBridge.num(ov.exp_h) || 1,
                    labels: [NMRBridge.text(ov.label) || "override"],
                    n_signals: 1,
                    has_exch: Boolean(ov.exchangeable),
                    near_solvent: false,
                    is_override: true
                });
            }
        }
        regions.sort(function (a, b) { return b.hi - a.hi; });
    }

    if (!regions.length) {
        return { norm_mode: "spec_no_valid_regions", audit: [], skipped_absent: skippedAbsent, skipped_water_buried: [] };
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
    var skippedWater = [];
    var activeRegions = [];
    for (i = 0; i < regions.length; i++) {
        var reg = regions[i];
        var meas = reg.iv.integralValue(newNorm);
        var inWaterZone = reg.near_solvent;
        if (!inWaterZone && waterBand) {
            // Overlap between [reg.lo, reg.hi] and waterBand
            if (reg.hi >= waterBand[0] && reg.lo <= waterBand[1]) {
                inWaterZone = true;
            }
        }
        // Skip brackets heavily swamped by a giant H2O/solvent peak (>=2.2x exp_H AND >=+1.5H excess)
        if (!reg.is_override && inWaterZone && meas >= Math.max(reg.exp_h * 2.2, reg.exp_h + 1.5)) {
            skippedWater.push(
                reg.hi.toFixed(2) + "-" + reg.lo.toFixed(2) + " (" + reg.labels.join("+") +
                ": " + meas.toFixed(2) + "H vs exp " + reg.exp_h + "H)"
            );
            audit.push({
                hi: Number(reg.hi.toFixed(2)),
                lo: Number(reg.lo.toFixed(2)),
                meas_H: Number(meas.toFixed(2)),
                exp_H: reg.exp_h,
                labels: reg.labels.join("+"),
                status: "skipped_water_buried"
            });
            continue;
        }
        intList.append(reg.iv);
        activeRegions.push({
            lo: reg.lo,
            hi: reg.hi,
            is_singlet_only: Boolean(reg.is_singlet_only)
        });
        var tol = Math.max(0.25, 0.20 * reg.exp_h);
        var st = "ok";
        if (meas > reg.exp_h + tol) {
            st = inWaterZone ? "high_solvent_or_water_overlap" : "high_possible_impurity_or_water";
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
    return {
        norm_mode: normNote,
        audit: audit,
        skipped_absent: skippedAbsent,
        skipped_water_buried: skippedWater,
        active_regions: activeRegions
    };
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
        var autoRefMode = (req.auto_ref !== undefined && req.auto_ref !== null) ? (Boolean(req.auto_ref) ? "on" : "off") : "auto";
        var autoBaselineMode = (req.auto_baseline !== undefined && req.auto_baseline !== null) ? (Boolean(req.auto_baseline) ? "on" : "off") : "auto";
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
        var includeDept = Boolean(req.include_dept);
        var include2D = (req.include_2d !== undefined && req.include_2d !== null) ? Boolean(req.include_2d) : true;
        var keepDuplicates = Boolean(req.keep_duplicates);
        var specProtons = (req.spec_protons && req.spec_protons.length) ? req.spec_protons : null;
        var specCarbons = (req.spec_carbons && req.spec_carbons.length) ? req.spec_carbons : null;
        var specIntOverrides = (req.spec_integral_overrides && req.spec_integral_overrides.length) ? req.spec_integral_overrides : null;
        var minSpecC = null;
        var maxProtSpecC = null;
        if (specCarbons) {
            var cVals = [];
            var protCVals = [];
            for (var sck = 0; sck < specCarbons.length; sck++) {
                var scObj0 = specCarbons[sck];
                var sv = (typeof scObj0 === "number") ? scObj0 : Number(scObj0.dC);
                if (isFinite(sv)) {
                    cVals.push(sv);
                    var ct0 = (typeof scObj0 === "object" && scObj0 && scObj0.ctype) ? String(scObj0.ctype).toUpperCase() : "";
                    if (ct0 && ct0 !== "C") { protCVals.push(sv); }
                }
            }
            if (cVals.length) { minSpecC = Math.min.apply(null, cVals); }
            if (protCVals.length) { maxProtSpecC = Math.max.apply(null, protCVals); }
        }

        // Remove DEPT-only pages AND redundant stacked (13C + DEPT) comparison pages when a clean standalone 13C page already exists
        var removedDeptPages = 0;
        if (!includeDept) {
            var initPages = doc.pages();
            var hasStandalone13C = false;
            var pageFlags = [];
            for (var dp = 0; dp < initPages.length; dp++) {
                var dItems = initPages[dp].itemsByName("NMR Spectrum");
                var fl = { hasDept: false, hasOther: false, has1H: false, has13C: false, has2D: false };
                if (dItems && dItems.length) {
                    for (var dj = 0; dj < dItems.length; dj++) {
                        var dsp = new NMRSpectrum(dItems[dj]);
                        if (!dsp.isValid()) { continue; }
                        var dOrigIdx = dsp.curSpecIndex;
                        var dCnt = NMRBridge.num(dsp.specCount);
                        if (!dCnt || dCnt < 1) { dCnt = 1; }
                        for (var dk = 0; dk < dCnt; dk++) {
                            if (dCnt > 1) { try { dsp.curSpecIndex = dk; } catch (esci) {} }
                            if (dsp.dimCount >= 2) {
                                fl.has2D = true;
                                fl.hasOther = true;
                            } else if (NMRBridge.isDept1D(dsp)) {
                                fl.hasDept = true;
                            } else {
                                fl.hasOther = true;
                                var dnuc = NMRBridge.text(dsp.nucleus(1, false));
                                if (dnuc === "1H") { fl.has1H = true; }
                                if (dnuc === "13C") { fl.has13C = true; }
                            }
                        }
                        if (dCnt > 1 && dOrigIdx !== null && dOrigIdx !== undefined) {
                            try { dsp.curSpecIndex = dOrigIdx; } catch (erdi) {}
                        }
                    }
                }
                if (fl.has13C && !fl.hasDept && !fl.has1H && !fl.has2D) {
                    hasStandalone13C = true;
                }
                pageFlags.push(fl);
            }
            var deptPagesToDelete = [];
            for (var dp2 = 0; dp2 < initPages.length; dp2++) {
                var f2 = pageFlags[dp2];
                var isPureDept = f2.hasDept && !f2.hasOther;
                var isRedundantStackedDept = f2.hasDept && hasStandalone13C && !f2.has1H && !f2.has2D;
                if (isPureDept || isRedundantStackedDept) {
                    deptPagesToDelete.push(initPages[dp2]);
                }
            }
            if (deptPagesToDelete.length) {
                try {
                    doc.deletePages(deptPagesToDelete);
                    removedDeptPages = deptPagesToDelete.length;
                } catch (edpDel) {}
            }
        }

        // Deduplicate redundant copies of the exact same 1D (1H/13C) or 2D experiment page (common in user-edited .mnova files)
        var removedDupPages = 0;
        if (!keepDuplicates && isMnovaInput) {
            var candPages = doc.pages();
            var dupGroups = {};
            for (var qp = 0; qp < candPages.length; qp++) {
                var qItems = candPages[qp].itemsByName("NMR Spectrum");
                if (!qItems || qItems.length !== 1) { continue; }
                var qsp = new NMRSpectrum(qItems[0]);
                if (!qsp.isValid()) { continue; }
                var qCnt = NMRBridge.num(qsp.specCount);
                if (qCnt && qCnt > 1) { continue; }
                var qDim = qsp.dimCount;
                var qKey = null;
                var qScore = -qp * 0.01;
                if (qDim === 1) {
                    var qNuc = NMRBridge.text(qsp.nucleus(1, false));
                    if ((qNuc !== "1H" && qNuc !== "13C") || NMRBridge.isDept1D(qsp)) { continue; }
                    var qFreq = NMRBridge.displayFreq(qNuc, NMRBridge.num(qsp.frequency(1)));
                    var qSolv = NMRBridge.text(qsp.solventName(false)).toLowerCase().replace(/[^a-z0-9]/g, "");
                    var qPts = NMRBridge.num(qsp.count()) || 0;
                    var qPulse = NMRBridge.text(NMRBridge.safe(function () { return qsp.getParam("Pulse Sequence"); }, [], "ps")).toLowerCase();
                    var qSwBin = Math.round((NMRBridge.num(qsp.scaleWidth()) || 0) / 50.0);
                    qKey = "1D|" + qNuc + "|" + qFreq + "|" + qSolv + "|" + qPts + "|" + qPulse + "|" + qSwBin;
                    var qMultCnt = (qsp.multiplets() ? qsp.multiplets().count : 0);
                    var qPkCnt = (qsp.peaks() ? qsp.peaks().count : 0);
                    var qIntCnt = (qsp.integrals() ? qsp.integrals().count : 0);
                    qScore += (qMultCnt > 0 ? 100 : 0) + Math.min(qPkCnt, 50) + (qIntCnt > 0 ? 10 : 0);
                } else if (qDim === 2) {
                    var qN1 = NMRBridge.text(qsp.nucleus(1, false));
                    var qN2 = NMRBridge.text(qsp.nucleus(2, false));
                    var qP2 = NMRBridge.text(NMRBridge.safe(function () { return qsp.getParam("Pulse Sequence"); }, [], "ps")).toLowerCase();
                    var qTitle2 = NMRBridge.text(qsp.title).toLowerCase();
                    var qC1 = NMRBridge.num(qsp.count(1)) || 0;
                    var qC2 = NMRBridge.num(qsp.count(2)) || 0;
                    qKey = "2D|" + qN1 + "|" + qN2 + "|" + qP2 + "|" + qTitle2 + "|" + qC1 + "|" + qC2;
                }
                if (qKey) {
                    if (!dupGroups[qKey]) { dupGroups[qKey] = []; }
                    dupGroups[qKey].push({ page: candPages[qp], score: qScore });
                }
            }
            var dupPagesToDelete = [];
            for (var dkKey in dupGroups) {
                if (!dupGroups.hasOwnProperty(dkKey)) { continue; }
                var grpD = dupGroups[dkKey];
                if (grpD.length <= 1) { continue; }
                grpD.sort(function (a, b) { return b.score - a.score; });
                for (var gdi = 1; gdi < grpD.length; gdi++) {
                    dupPagesToDelete.push(grpD[gdi].page);
                }
            }
            if (dupPagesToDelete.length) {
                try {
                    doc.deletePages(dupPagesToDelete);
                    removedDupPages = dupPagesToDelete.length;
                } catch (edupDel) {}
            }
        }

        var pages = doc.pages();
        var processed = [];
        var processed2D = [];
        var processedPages = [];
        var docRanges = { h: null, c: null, c_hsqc: null };
        var clean1HSpec = null;
        var clean13CSpec = null;
        var appliedRef1H = null;
        var appliedRef13C = null;

        function isNearSpecProton(delta, tolPpm) {
            if (!specProtons) { return false; }
            for (var spk = 0; spk < specProtons.length; spk++) {
                if (Math.abs(delta - specProtons[spk].center_ppm) <= tolPpm) { return true; }
            }
            return false;
        }

        function isNearSpecCarbon(delta, tolPpm, freqMHz) {
            if (!specCarbons) { return false; }
            var fM = (freqMHz && freqMHz > 30) ? freqMHz : 150.0;
            for (var sck2 = 0; sck2 < specCarbons.length; sck2++) {
                var scIt = specCarbons[sck2];
                var sv2 = (typeof scIt === "number") ? scIt : Number(scIt.dC);
                if (!isFinite(sv2)) { continue; }
                if (Math.abs(delta - sv2) <= tolPpm) { return true; }
                if (typeof scIt === "object" && scIt) {
                    var jHz = Number(scIt.j_split_hz || 0);
                    var spPpm = (jHz > 0) ? (jHz / fM) : Number(scIt.split_ppm || 0);
                    if (spPpm >= 0.04) {
                        var hSp = 0.5 * spPpm;
                        if (Math.abs(delta - (sv2 + hSp)) <= tolPpm || Math.abs(delta - (sv2 - hSp)) <= tolPpm) {
                            return true;
                        }
                    }
                }
            }
            return false;
        }

        function countCompoundPeaks(spObj, nucStr, solvStr) {
            var pks = spObj.peaks();
            if (!pks || !pks.count) { return 0; }
            var cntC = 0;
            for (var k = 0; k < pks.count; k++) {
                var po = new Peak(pks.at(k));
                var ptn = NMRBridge.peakTypeName(po.type);
                var pd = po.delta(1);
                if (ptn === "Compound") {
                    if (nucStr === "13C" && NMRBridge.isSolvent13CPeak(pd, solvStr)) { continue; }
                    cntC++;
                }
            }
            return cntC;
        }

        function classify2DTag(sp2) {
            var et = NMRBridge.text(sp2.experimentType).toUpperCase();
            var ps = NMRBridge.text(NMRBridge.safe(function () { return sp2.getParam("Pulse Sequence"); }, [], "ps")).toUpperCase();
            var tt = NMRBridge.text(sp2.title).toUpperCase();
            var blob = et + " " + ps + " " + tt;
            if (blob.indexOf("HSQC") >= 0 || blob.indexOf("HMQC") >= 0) { return "HSQC"; }
            if (blob.indexOf("HMBC") >= 0) { return "HMBC"; }
            if (blob.indexOf("NOESY") >= 0) { return "NOESY"; }
            if (blob.indexOf("ROESY") >= 0) { return "ROESY"; }
            if (blob.indexOf("TOCSY") >= 0) { return "TOCSY"; }
            if (blob.indexOf("COSY") >= 0) { return "COSY"; }
            return "2D";
        }

        for (var p = 0; p < pages.length; p++) {
            var items = pages[p].itemsByName("NMR Spectrum");
            for (var j = 0; j < items.length; j++) {
                var spec = new NMRSpectrum(items[j]);
                if (!spec.isValid() || spec.dimCount !== 1) { continue; }

                var nuc = NMRBridge.text(spec.nucleus(1, false));
                var expType = NMRBridge.text(spec.experimentType);
                if (nuc !== "1H" && nuc !== "13C") { continue; }
                if (!includeDept && NMRBridge.isDept1D(spec)) { continue; }

                var solvName = NMRBridge.text(spec.solventName(false));
                var specFreqMHz = NMRBridge.num(spec.frequency(1)) || (nuc === "13C" ? 150.0 : 600.0);
                var refTol = (nuc === "13C") ? 0.08 : 0.012;
                // Smart auto-referencing: always for raw Bruker; for .mnova, NEVER re-reference if user already
                // calibrated either residual solvent (±0.012 1H / ±0.08 13C) OR TMS (±0.005 1H / ±0.025 13C) —
                // UNLESS a provided --spec unmistakably aligns with solvent referencing (catches unreferenced raw
                // Bruker .mnova files whose CDCl3=77.01 happens to place TMS near 0.00 while spec is on 77.16)!
                var solvCheckBefore = NMRBridge.detectSolventOffset(spec, nuc, solvName);
                var tmsCalOk = isMnovaInput ? NMRBridge.isTmsCalibrated(spec, nuc) : false;
                var doAutoRef = false;
                if (autoRefMode === "on") {
                    doAutoRef = true;
                } else if (autoRefMode === "auto") {
                    if (!isMnovaInput) {
                        doAutoRef = true;
                    } else if (solvCheckBefore) {
                        if (Math.abs(solvCheckBefore.offset) > refTol) {
                            if (!tmsCalOk) {
                                doAutoRef = true;
                            } else {
                                var refSpecItems = (nuc === "13C") ? specCarbons : specProtons;
                                if (NMRBridge.specPrefersSolventRef(spec, nuc, solvName, solvCheckBefore.offset, refSpecItems)) {
                                    doAutoRef = true;
                                }
                            }
                        }
                    }
                }

                var prInitChk = new NMRProcessing(spec.proc);
                var origBcApply = Boolean(prInitChk.getParameter("BC.Apply"));
                var origBcAlg = NMRBridge.text(prInitChk.getParameter("BC.algorithm")).replace(/\s+/g, "");
                var origManualRefApply = Boolean(prInitChk.getParameter("Ref.Apply") && !prInitChk.getParameter("Ref.ReferenceBySolvent"));

                // Smart baseline check: always for raw Bruker; for .mnova 13C, flatten significant glass-tube baseline hump
                // with Whittaker — AND guard against saved .mnova files with BC.Apply=true & BC.algorithm="" (which
                // otherwise revert to a giant U-shaped bowl when spec.process(pr) re-executes the processing stack!).
                var doAutoBaseline = false;
                var bcAlgToUse = (nuc === "1H") ? "Bernstein" : "Whittaker";
                if (autoBaselineMode === "on") {
                    doAutoBaseline = true;
                } else if (autoBaselineMode === "auto") {
                    if (!isMnovaInput) {
                        doAutoBaseline = true;
                    } else if (nuc === "13C") {
                        var cStatsPre = NMRBridge.measure13CStats(spec, solvName);
                        if (!cStatsPre || cStatsPre.drift > 0.25 * cStatsPre.sigma || !origBcAlg || origBcAlg === "PolyFit") {
                            doAutoBaseline = true;
                        }
                    } else if (nuc === "1H" && origBcApply && !origBcAlg) {
                        doAutoBaseline = true;
                    }
                }

                // Capture any existing saved 1H multiplets BEFORE hiding/reanalyzing (for _NMR.txt provenance)
                var savedMults = (nuc === "1H") ? NMRBridge.extractSaved1HMultiplets(spec) : [];

                var existingPeaks = spec.peaks() ? spec.peaks().count : 0;
                var existingInts = spec.integrals() ? spec.integrals().count : 0;
                var useSpecGuided1H = (nuc === "1H") && Boolean(specProtons);
                // If spec is provided and 1H only has a handful of ad-hoc hand-clicked peaks (<50% of spec protons), pick full SI peaks on the new copy
                var incomplete1HPeaks = useSpecGuided1H && existingPeaks > 0 && existingPeaks < Math.max(6, Math.floor(specProtons.length * 0.5));
                var doPeaks = forceReanalyze || doAutoRef || (existingPeaks === 0) || incomplete1HPeaks;
                var doAutoInts = (nuc === "1H") && (!useSpecGuided1H) && (forceReanalyze || (existingInts === 0));

                // Snapshot existing peaks before forced/re-referenced analysis so dilute spectra can never lose peaks
                var origPeaksBackup = null;
                var origCompCount = 0;
                if (doPeaks && existingPeaks > 0) {
                    try {
                        var oldPksList = spec.peaks();
                        origPeaksBackup = new Peaks();
                        for (var opi = 0; opi < oldPksList.count; opi++) {
                            var opk = new Peak(oldPksList.at(opi));
                            origPeaksBackup.append(opk);
                            if (NMRBridge.peakTypeName(opk.type) === "Compound") {
                                if (!(nuc === "13C" && NMRBridge.isSolvent13CPeak(opk.delta(1), solvName))) {
                                    origCompCount++;
                                }
                            }
                        }
                    } catch (eBak) { origPeaksBackup = null; }
                    try { spec.setPeaks(new Peaks()); } catch (ecp) {}
                }
                if (doAutoInts && existingInts > 0) {
                    try { spec.setIntegrals(new Integrals()); } catch (eci) {}
                }

                var pr = new NMRProcessing(spec.proc);
                var needProc = false;
                var appliedShiftInfo = null;
                // On raw Bruker 1D 13C fid imports, Bruker's saved "Imported" PH1 can be inverted on wide-sweep 13C
                // (e.g. DMSO-d6 13C downfield >125 ppm pointing negative); run Metabonomics auto-phase cleanly.
                if (!isMnovaInput && nuc === "13C" && !NMRBridge.isDept1D(spec)) {
                    pr.setParameter("PC.Apply", true);
                    pr.setParameter("PC.Method", "Metabonomics");
                    needProc = true;
                }
                if (doAutoRef) {
                    pr.setParameter("Ref.Apply", true);
                    if (solvCheckBefore && Math.abs(solvCheckBefore.offset) > refTol) {
                        // Use exact 3-arg Ref.Shift(old, new): immune to Mnova's narrow built-in ReferenceBySolvent window!
                        pr.setParameter("Ref.ReferenceBySolvent", false);
                        pr.setParameter("Ref.Shift", solvCheckBefore.observed, solvCheckBefore.expected);
                        appliedShiftInfo = {
                            oldPpm: solvCheckBefore.observed,
                            newPpm: solvCheckBefore.expected,
                            shift: Number((solvCheckBefore.expected - solvCheckBefore.observed).toFixed(4))
                        };
                    } else {
                        pr.setParameter("Ref.ReferenceBySolvent", true);
                    }
                    needProc = true;
                }
                if (doAutoBaseline) {
                    pr.setParameter("BC.Apply", true);
                    pr.setParameter("BC.algorithm", bcAlgToUse);
                    if (bcAlgToUse === "Whittaker") {
                        pr.setParameter("BC.Filter", 0);
                    } else if (bcAlgToUse === "Bernstein") {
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

                // Post-process verification: guarantee referencing AND 13C baseline actually landed cleanly!
                var solvCheckAfter = NMRBridge.detectSolventOffset(spec, nuc, solvName);
                if (doAutoRef && solvCheckAfter && Math.abs(solvCheckAfter.offset) > refTol) {
                    try {
                        spec.reference(1, solvCheckAfter.observed, solvCheckAfter.expected);
                        spec.update();
                        if (!appliedShiftInfo) {
                            appliedShiftInfo = {
                                oldPpm: solvCheckAfter.observed,
                                newPpm: solvCheckAfter.expected,
                                shift: Number((solvCheckAfter.expected - solvCheckAfter.observed).toFixed(4))
                            };
                        } else {
                            appliedShiftInfo.shift = Number((appliedShiftInfo.shift + (solvCheckAfter.expected - solvCheckAfter.observed)).toFixed(4));
                        }
                        solvCheckAfter = NMRBridge.detectSolventOffset(spec, nuc, solvName);
                    } catch (eRefPost) {}
                }
                if (nuc === "13C" && autoBaselineMode !== "off") {
                    var cStatsPost = NMRBridge.measure13CStats(spec, solvName);
                    if (cStatsPost && cStatsPost.drift > 0.40 * cStatsPost.sigma) {
                        try {
                            var prBcFix = new NMRProcessing(spec.proc);
                            prBcFix.setParameter("BC.Apply", true);
                            prBcFix.setParameter("BC.algorithm", "Whittaker");
                            prBcFix.setParameter("BC.Filter", 0);
                            if (doPeaks) {
                                prBcFix.setParameter("PP.Method", "GSD");
                                prBcFix.setParameter("PP.AutoClassify", true);
                                prBcFix.setParameter("PP.Apply", true);
                            }
                            spec.process(prBcFix);
                            spec.update();
                            doAutoBaseline = true;
                            bcAlgToUse = "Whittaker";
                        } catch (eBcFix) {}
                    }
                }
                if (appliedShiftInfo && Math.abs(appliedShiftInfo.shift) > refTol) {
                    if (nuc === "13C" && !appliedRef13C) { appliedRef13C = appliedShiftInfo; }
                    if (nuc === "1H" && !appliedRef1H) { appliedRef1H = appliedShiftInfo; }
                }

                // Dilute-sample GSD sensitivity rescue: saved .mnova files often carry coarse PP.NoiseFactor=10,
                // which misses compound carbons or weaker aliphatic 1H multiplets when solvent/HOD/TMS is huge.
                if (doPeaks) {
                    var gsdCompNow = countCompoundPeaks(spec, nuc, solvName);
                    var minExpectedComp = (nuc === "13C" && specCarbons)
                        ? Math.max(3, Math.floor(specCarbons.length * 0.40))
                        : ((nuc === "1H" && specProtons) ? Math.max(4, Math.floor(specProtons.length * 0.40)) : 1);
                    var specCovLow = false;
                    if (nuc === "1H" && specProtons) {
                        var pksCovH = spec.peaks();
                        var totHSpec = 0, hitHSpec = 0;
                        for (var shi = 0; shi < specProtons.length; shi++) {
                            if (specProtons[shi].exchangeable) { continue; }
                            totHSpec++;
                            var tPpmH = specProtons[shi].center_ppm;
                            if (pksCovH) {
                                for (var phi = 0; phi < pksCovH.count; phi++) {
                                    var pkH = new Peak(pksCovH.at(phi));
                                    if (Math.abs(pkH.delta(1) - tPpmH) <= 0.06) { hitHSpec++; break; }
                                }
                            }
                        }
                        if (totHSpec >= 4 && hitHSpec < Math.ceil(totHSpec * 0.75)) { specCovLow = true; }
                    } else if (nuc === "13C" && specCarbons) {
                        var pksCovC = spec.peaks();
                        var totCSpec = 0, hitCSpec = 0;
                        for (var sci2 = 0; sci2 < specCarbons.length; sci2++) {
                            var scCovObj = specCarbons[sci2];
                            var tDc2c = (typeof scCovObj === "number") ? scCovObj : Number(scCovObj.dC);
                            if (!isFinite(tDc2c) || NMRBridge.isSolvent13CPeak(tDc2c, solvName)) { continue; }
                            var covSplit = (typeof scCovObj === "object" && scCovObj)
                                ? ((Number(scCovObj.j_split_hz || 0) > 0) ? (Number(scCovObj.j_split_hz) / specFreqMHz) : Number(scCovObj.split_ppm || 0))
                                : 0;
                            var covHalf = (covSplit >= 0.06) ? (0.5 * covSplit) : 0;
                            totCSpec++;
                            if (pksCovC) {
                                for (var pci = 0; pci < pksCovC.count; pci++) {
                                    var pkCd = (new Peak(pksCovC.at(pci))).delta(1);
                                    if (covHalf > 0) {
                                        if (Math.abs(pkCd - (tDc2c + covHalf)) <= 0.30 || Math.abs(pkCd - (tDc2c - covHalf)) <= 0.30) { hitCSpec++; break; }
                                    } else if (Math.abs(pkCd - tDc2c) <= 0.35) { hitCSpec++; break; }
                                }
                            }
                        }
                        if (totCSpec >= 4 && hitCSpec < Math.ceil(totCSpec * 0.70)) { specCovLow = true; }
                    }
                    if (gsdCompNow < minExpectedComp || specCovLow) {
                        try {
                            var prSens = new NMRProcessing(spec.proc);
                            prSens.setParameter("PP.Method", "GSD");
                            prSens.setParameter("PP.Sensitivity", 1);
                            prSens.setParameter("PP.NoiseFactor", nuc === "13C" ? 3.0 : 3.5);
                            prSens.setParameter("PP.AutoClassify", true);
                            prSens.setParameter("PP.Apply", true);
                            spec.process(prSens);
                            spec.update();
                            gsdCompNow = countCompoundPeaks(spec, nuc, solvName);
                        } catch (eSens) {}
                    }
                    // Last-resort safeguard: if GSD still found fewer compound peaks than original .mnova and no ref shift occurred, restore backup
                    if (gsdCompNow < origCompCount && !doAutoRef && origPeaksBackup && origPeaksBackup.count > 0) {
                        try {
                            spec.setPeaks(origPeaksBackup);
                            spec.update();
                        } catch (eRest) {}
                    }
                }

                // Clean up noisy Artifact / false H2O / duplicate solvent / PDMS 1.0 ppm / GSD-shoulder peaks for crisp SI appearance
                var rawPeaks = spec.peaks();
                var maxCompInt = 0, pi, pkObj, pType;
                var needPeakCleanup = Boolean(rawPeaks) && (doPeaks || useSpecGuided1H || (nuc === "13C" && Boolean(specCarbons)));
                if (needPeakCleanup) {
                    var compCandidates = [], solv13CCands = [], otherKept = [], mainSolv1H = null, mainSolv13C = null;
                    var solvRefH = (nuc === "1H") ? NMRBridge.solventRef(solvName, "1H") : null;
                    var solvRefC = (nuc === "13C") ? NMRBridge.solventRef(solvName, "13C") : null;
                    for (pi = 0; pi < rawPeaks.count; pi++) {
                        pkObj = new Peak(rawPeaks.at(pi));
                        pType = NMRBridge.peakTypeName(pkObj.type);
                        var pkDelta = pkObj.delta(1);
                        if (pType === "Compound") {
                            // Drop TMS/PDMS silicone grease (<2.0 ppm) on 13C when spec has no carbon below 5 ppm
                            if (nuc === "13C" && minSpecC !== null && minSpecC > 5.0 && pkDelta < 2.0) { continue; }
                            // Drop TMS (0.00 ppm) on 1H unless explicitly assigned (prevents giant TMS from poisoning maxCompInt!)
                            if (nuc === "1H" && Math.abs(pkDelta) <= 0.05 && !isNearSpecProton(pkDelta, 0.05)) { continue; }
                            // Drop stray blue Compound duplicate sitting right on residual 1H solvent unless explicitly assigned in spec
                            if (nuc === "1H" && solvRefH !== null && Math.abs(pkDelta - solvRefH) <= 0.025 && !isNearSpecProton(pkDelta, 0.03)) { continue; }
                            if (pkObj.intensity > maxCompInt) { maxCompInt = pkObj.intensity; }
                            compCandidates.push({ pk: pkObj, delta: pkDelta, inten: pkObj.intensity });
                        } else if (pType === "Solvent") {
                            if (nuc === "1H") {
                                if (solvRefH !== null && Math.abs(pkDelta - solvRefH) <= 0.06) {
                                    // Keep only the single tallest residual solvent peak (prevents duplicate CDCl3 labels)
                                    if (!mainSolv1H || pkObj.intensity > mainSolv1H.intensity) {
                                        mainSolv1H = pkObj;
                                    }
                                } else if (isNearSpecProton(pkDelta, 0.05)) {
                                    // False-positive Mnova "H2O" tag on a real compound proton (e.g. H3-23 at 1.88 or H3-20 at 1.47)!
                                    try { pkObj.type = Peak.Compound; } catch (etp) {}
                                    if (pkObj.intensity > maxCompInt) { maxCompInt = pkObj.intensity; }
                                    compCandidates.push({ pk: pkObj, delta: pkDelta, inten: pkObj.intensity });
                                }
                                // Otherwise: 13C solvent satellites (7.43/7.08) or stray H2O -> omit when dropImpurities is true
                                else if (!dropImpurities) {
                                    otherKept.push(pkObj);
                                }
                            } else if (nuc === "13C") {
                                if (NMRBridge.isSolvent13CPeak(pkDelta, solvName)) {
                                    solv13CCands.push({ pk: pkObj, delta: pkDelta, inten: pkObj.intensity });
                                }
                            }
                        } else {
                            // Rescue genuine 13C/1H compound peaks falsely auto-tagged as Impurity/Artifact by Mnova
                            if (nuc === "13C" && specCarbons && !NMRBridge.isSolvent13CPeak(pkDelta, solvName) && isNearSpecCarbon(pkDelta, 0.18, specFreqMHz)) {
                                try { pkObj.type = Peak.Compound; } catch (etpc) {}
                                if (pkObj.intensity > maxCompInt) { maxCompInt = pkObj.intensity; }
                                compCandidates.push({ pk: pkObj, delta: pkDelta, inten: pkObj.intensity });
                                continue;
                            }
                            if (nuc === "1H" && useSpecGuided1H && isNearSpecProton(pkDelta, 0.05) && Math.abs(pkDelta) > 0.05) {
                                try { pkObj.type = Peak.Compound; } catch (etph) {}
                                if (pkObj.intensity > maxCompInt) { maxCompInt = pkObj.intensity; }
                                compCandidates.push({ pk: pkObj, delta: pkDelta, inten: pkObj.intensity });
                                continue;
                            }
                            if (dropArtifacts && pType === "Artifact") { continue; }
                            if (dropImpurities && (pType === "Impurity" || pType === "CS_Ref")) { continue; }
                            otherKept.push(pkObj);
                        }
                    }
                    // Keep ONLY the single center line of the 13C solvent multiplet (e.g. 77.2 CDCl3, 39.5 DMSO, 49.0 MeOD)
                    if (solv13CCands.length === 1) {
                        mainSolv13C = solv13CCands[0].pk;
                    } else if (solv13CCands.length >= 2) {
                        if (solvRefC !== null) {
                            solv13CCands.sort(function (a, b) {
                                var da = Math.abs(a.delta - solvRefC), db = Math.abs(b.delta - solvRefC);
                                if (Math.abs(da - db) > 0.01) { return da - db; }
                                return b.inten - a.inten;
                            });
                            mainSolv13C = solv13CCands[0].pk;
                        } else {
                            solv13CCands.sort(function (a, b) { return a.delta - b.delta; });
                            mainSolv13C = solv13CCands[Math.floor(solv13CCands.length / 2)].pk;
                        }
                    }
                    // Sort compound peaks tallest-first so apex wins over GSD sub-component shoulders
                    compCandidates.sort(function (a, b) { return b.inten - a.inten; });
                    var keptComp = [];
                    var useSpecGuided13C = (nuc === "13C") && Boolean(specCarbons);
                    for (pi = 0; pi < compCandidates.length; pi++) {
                        var cand = compCandidates[pi];
                        // In spec-guided 13C/1H mode, skip global maxCompInt cutoff (per-region Style-1 handles 1H and 1-to-1 matching handles 13C!)
                        // In blind 1H mode (e.g. DMSO-d6), allow gentler threshold (0.003) for broad downfield NH/OH/CHO (>=8.0 ppm).
                        var effMinRel = (nuc === "1H" && !useSpecGuided1H && cand.delta >= 8.0) ? Math.min(minRelPeak, 0.003) : minRelPeak;
                        if (doPeaks && !useSpecGuided13C && !useSpecGuided1H && maxCompInt > 0 && cand.inten < maxCompInt * effMinRel) { continue; }
                        var isDupShoulder = false;
                        if (doPeaks) {
                            for (var ki2 = 0; ki2 < keptComp.length; ki2++) {
                                var prev = keptComp[ki2];
                                var dDiff = Math.abs(cand.delta - prev.delta);
                                if (nuc === "1H") {
                                    if (dDiff < 0.003) { isDupShoulder = true; break; }
                                } else {
                                    // Keep genuine 0.02 ppm-resolved 13C doublets (e.g. C-4/C-7) while dropping tiny GSD shoulders
                                    if (dDiff < 0.015 || (dDiff < 0.10 && cand.inten < prev.inten * 0.20)) {
                                        isDupShoulder = true; break;
                                    }
                                }
                            }
                        }
                        if (!isDupShoulder) { keptComp.push(cand); }
                    }

                    // Spec-guided 13C claiming (supports 13C-19F / 13C-31P resolved doublets + zero-wipeout guard):
                    // labels ONLY real peaks assigned to spec_carbons (auto-collapses equivalent 2C pairs, keeps resolved
                    // 0.02 ppm non-equivalent doublets and J_CF/J_CP split doublets, drops unclaimed impurity/lipid peaks).
                    var spec13CMatchWarn = null;
                    if (useSpecGuided13C && keptComp.length) {
                        var cTargets = [];
                        for (pi = 0; pi < specCarbons.length; pi++) {
                            var scItem = specCarbons[pi];
                            var dcT = (typeof scItem === "number") ? scItem : Number(scItem.dC);
                            if (!isFinite(dcT)) { continue; }
                            var jSplitHz = (typeof scItem === "object" && scItem) ? Number(scItem.j_split_hz || 0) : 0;
                            var splitPpm = (jSplitHz > 0) ? (jSplitHz / specFreqMHz) : ((typeof scItem === "object" && scItem) ? Number(scItem.split_ppm || 0) : 0);
                            var allowDbl = (typeof scItem === "object" && scItem) ? Boolean(scItem.allow_doublet) : false;
                            if (splitPpm >= 0.06) {
                                // Resolvable C-F / C-P doublet (>= 0.06 ppm, e.g. 1J_CF=240 Hz, 2J_CF=13-20 Hz): claim BOTH doublet arms!
                                var hSpT = 0.5 * splitPpm;
                                cTargets.push({ idx: pi, dC: dcT + hSpT, centerDc: dcT, isDoubletArm: true, allowDoublet: false, tolOverride: Math.min(0.30, Math.max(0.18, hSpT * 0.25)) });
                                cTargets.push({ idx: pi, dC: dcT - hSpT, centerDc: dcT, isDoubletArm: true, allowDoublet: false, tolOverride: Math.min(0.30, Math.max(0.18, hSpT * 0.25)) });
                            } else {
                                cTargets.push({ idx: pi, dC: dcT, centerDc: dcT, isDoubletArm: false, allowDoublet: allowDbl, tolOverride: null });
                            }
                        }
                        // Estimate any residual systematic 13C calibration bias (e.g. deliberate TMS vs CDCl3 offset)
                        // so adjacent carbons separated by 0.2-0.3 ppm never steal each other's peaks.
                        var cBias = 0.0;
                        var biasDiffs = [];
                        for (var tiB = 0; tiB < cTargets.length; tiB++) {
                            if (cTargets[tiB].isDoubletArm) { continue; }
                            var tDcB = cTargets[tiB].dC;
                            if (NMRBridge.isSolvent13CPeak(tDcB, solvName)) { continue; }
                            var bestD = 0.35, bestSigned = null;
                            for (var ciB = 0; ciB < keptComp.length; ciB++) {
                                if (NMRBridge.isSolvent13CPeak(keptComp[ciB].delta, solvName)) { continue; }
                                var sd = keptComp[ciB].delta - tDcB;
                                if (Math.abs(sd) < bestD) { bestD = Math.abs(sd); bestSigned = sd; }
                            }
                            if (bestSigned !== null) { biasDiffs.push(bestSigned); }
                        }
                        if (biasDiffs.length >= 6) {
                            var medB = NMRBridge.median(biasDiffs);
                            var inlB = 0;
                            for (var bi = 0; bi < biasDiffs.length; bi++) {
                                if (Math.abs(biasDiffs[bi] - medB) <= 0.05) { inlB++; }
                            }
                            if (inlB >= 0.60 * biasDiffs.length && Math.abs(medB) >= 0.06 && Math.abs(medB) <= 0.25) {
                                cBias = medB;
                            }
                        }
                        // Build all candidate (target, peak) pairs within ±0.35 ppm (tighter ±0.15 near solvent)
                        var cPairs = [];
                        for (var tiC = 0; tiC < cTargets.length; tiC++) {
                            var tObj = cTargets[tiC];
                            var tDc = tObj.dC;
                            var maxTol = NMRBridge.isSolvent13CPeak(tDc, solvName) ? 0.15 : (tObj.tolOverride || 0.35);
                            for (var ciC = 0; ciC < keptComp.length; ciC++) {
                                if (NMRBridge.isSolvent13CPeak(keptComp[ciC].delta, solvName)) { continue; }
                                var cDist = Math.abs((keptComp[ciC].delta - cBias) - tDc);
                                if (cDist <= maxTol) {
                                    cPairs.push({ ti: tiC, ci: ciC, dist: cDist, inten: keptComp[ciC].inten });
                                }
                            }
                        }
                        cPairs.sort(function (a, b) {
                            if (Math.abs(a.dist - b.dist) > 0.015) { return a.dist - b.dist; }
                            return b.inten - a.inten;
                        });
                        var usedT = {}, usedC = {}, claimedByDc = [], claimedComp = [], claimedParents = {};
                        for (pi = 0; pi < cPairs.length; pi++) {
                            var prC = cPairs[pi];
                            if (usedT[prC.ti] || usedC[prC.ci]) { continue; }
                            var tObj2 = cTargets[prC.ti];
                            var tDc2 = tObj2.dC;
                            var pkCand = keptComp[prC.ci];
                            // If a sibling non-equivalent target at nearly the same dC (±0.08 ppm) already claimed a peak,
                            // only claim a second distinct peak if it is genuinely resolved nearby (±0.10 ppm) AND >=25% height
                            var siblingTooFar = false;
                            if (!tObj2.isDoubletArm) {
                                for (var sbi = 0; sbi < claimedByDc.length; sbi++) {
                                    if (!claimedByDc[sbi].isDoubletArm && Math.abs(claimedByDc[sbi].tDc - tDc2) <= 0.08) {
                                        if (Math.abs(pkCand.delta - claimedByDc[sbi].pkDelta) > 0.10 || pkCand.inten < claimedByDc[sbi].pkInten * 0.25) {
                                            siblingTooFar = true;
                                            break;
                                        }
                                    }
                                }
                            }
                            if (siblingTooFar) { continue; }
                            usedT[prC.ti] = true;
                            usedC[prC.ci] = true;
                            claimedParents[tObj2.idx] = true;
                            claimedByDc.push({ tDc: tDc2, pkDelta: pkCand.delta, pkInten: pkCand.inten, isDoubletArm: tObj2.isDoubletArm });
                            claimedComp.push(pkCand);
                        }
                        // Fallback symmetric C-F / C-P doublet recovery for fluorinated/phosphorus compounds when J_CF was not in footnote
                        for (var td = 0; td < cTargets.length; td++) {
                            var tdObj = cTargets[td];
                            if (usedT[td] || !tdObj.allowDoublet || tdObj.isDoubletArm) { continue; }
                            var dCent = tdObj.dC;
                            var bestPair = null, bestPairErr = 1e9;
                            for (var ca = 0; ca < keptComp.length; ca++) {
                                if (usedC[ca] || NMRBridge.isSolvent13CPeak(keptComp[ca].delta, solvName)) { continue; }
                                var dA = keptComp[ca].delta - cBias;
                                if (dA <= dCent + 0.03 || dA > dCent + 1.10) { continue; }
                                for (var cb = 0; cb < keptComp.length; cb++) {
                                    if (cb === ca || usedC[cb] || NMRBridge.isSolvent13CPeak(keptComp[cb].delta, solvName)) { continue; }
                                    var dB = keptComp[cb].delta - cBias;
                                    if (dB >= dCent - 0.03 || dB < dCent - 1.10) { continue; }
                                    var midErr = Math.abs(0.5 * (dA + dB) - dCent);
                                    var intRatio = Math.min(keptComp[ca].inten, keptComp[cb].inten) / Math.max(keptComp[ca].inten, keptComp[cb].inten, 1e-9);
                                    if (midErr <= 0.12 && intRatio >= 0.45 && midErr < bestPairErr) {
                                        bestPairErr = midErr;
                                        bestPair = [ca, cb];
                                    }
                                }
                            }
                            if (bestPair) {
                                usedT[td] = true;
                                usedC[bestPair[0]] = true;
                                usedC[bestPair[1]] = true;
                                claimedParents[tdObj.idx] = true;
                                claimedComp.push(keptComp[bestPair[0]]);
                                claimedComp.push(keptComp[bestPair[1]]);
                            }
                        }
                        // Real-matrix dilute-13C apex rescue: on dilute/lipid-contaminated spectra, Mnova GSD can skip
                        // genuine 4.0-5.5σ compound carbons dwarfed by 100x lipid/solvent peaks. Strictly require a
                        // sharp >=4.0σ local maximum within ±0.15 ppm (NEVER fabricates noise <4.0σ!).
                        var cStatsResc = NMRBridge.measure13CStats(spec, solvName);
                        if (cStatsResc && cStatsResc.sigma > 0) {
                            var nR = NMRBridge.num(spec.count());
                            var hzR = NMRBridge.num(spec.hz());
                            var swR = NMRBridge.num(spec.scaleWidth());
                            var freqR = NMRBridge.num(spec.frequency(1));
                            if (nR > 64 && hzR !== null && swR !== null && freqR) {
                                var ppm0R = (hzR + swR) / freqR;
                                var dPpmR = (-swR / nR) / freqR;
                                for (var tr = 0; tr < cTargets.length; tr++) {
                                    if (usedT[tr]) { continue; }
                                    var tDcR = cTargets[tr].dC;
                                    if (NMRBridge.isSolvent13CPeak(tDcR, solvName)) { continue; }
                                    var iA = Math.max(1, Math.min(nR - 2, Math.round(((tDcR + 0.15) - ppm0R) / dPpmR)));
                                    var iB = Math.max(1, Math.min(nR - 2, Math.round(((tDcR - 0.15) - ppm0R) / dPpmR)));
                                    var rLoIdx = Math.min(iA, iB), rHiIdx = Math.max(iA, iB);
                                    var bestValR = -1e30, bestIdxR = -1;
                                    for (var kr = rLoIdx; kr <= rHiIdx; kr++) {
                                        var vr = spec.real(kr);
                                        if (vr > spec.real(kr - 1) && vr >= spec.real(kr + 1) && vr > bestValR) {
                                            bestValR = vr;
                                            bestIdxR = kr;
                                        }
                                    }
                                    if (bestIdxR < 0) { continue; }
                                    var snrR = (bestValR - cStatsResc.med) / cStatsResc.sigma;
                                    if (snrR < 4.0) { continue; }
                                    var exactPpmR = ppm0R + bestIdxR * dPpmR;
                                    var tooCloseClaimed = false;
                                    for (var cc = 0; cc < claimedComp.length; cc++) {
                                        if (Math.abs(exactPpmR - claimedComp[cc].delta) < 0.02) {
                                            tooCloseClaimed = true;
                                            break;
                                        }
                                    }
                                    if (tooCloseClaimed) { continue; }
                                    try {
                                        var newPkR = new Peak(exactPpmR, spec);
                                        try { newPkR.type = Peak.Compound; } catch (etpr) {}
                                        usedT[tr] = true;
                                        claimedParents[cTargets[tr].idx] = true;
                                        claimedComp.push({ pk: newPkR, delta: exactPpmR, inten: bestValR });
                                    } catch (ePkNew) {}
                                }
                            }
                        }
                        var nClaimedParents = 0;
                        for (var cpKey in claimedParents) { if (claimedParents.hasOwnProperty(cpKey)) { nClaimedParents++; } }
                        // Zero-wipeout guard: never silently erase all 13C peaks if spec matching catastrophically fails!
                        if (specCarbons.length >= 4 && nClaimedParents < Math.min(3, Math.ceil(specCarbons.length * 0.15)) && keptComp.length >= 5) {
                            spec13CMatchWarn = "Low spec-to-13C match (" + nClaimedParents + "/" + specCarbons.length + "); kept full GSD peaks to prevent wipeout";
                        } else {
                            keptComp = claimedComp;
                        }
                    }

                    // If Mnova was ALREADY rendering a user manual reference label before our run at the same ppm as
                    // mainSolv1H / mainSolv13C, omit the duplicate Peak.Solvent label; keep it when we auto-referenced!
                    var manualRefPpm = null;
                    if (!doAutoRef && origManualRefApply) {
                        try {
                            var prRefChk = new NMRProcessing(spec.proc);
                            var rSh = prRefChk.getParameter("Ref.Shift");
                            if (rSh && rSh.length >= 2 && isFinite(Number(rSh[1]))) {
                                manualRefPpm = Number(rSh[1]);
                            }
                        } catch (emr) {}
                    }
                    if (mainSolv1H && manualRefPpm !== null && Math.abs(mainSolv1H.delta(1) - manualRefPpm) <= 0.15) {
                        mainSolv1H = null;
                    }
                    if (mainSolv13C && manualRefPpm !== null && Math.abs(mainSolv13C.delta(1) - manualRefPpm) <= 0.6) {
                        mainSolv13C = null;
                    }

                    var keptPeaks = new Peaks();
                    for (pi = 0; pi < keptComp.length; pi++) { keptPeaks.append(keptComp[pi].pk); }
                    if (mainSolv1H) { keptPeaks.append(mainSolv1H); }
                    if (mainSolv13C) { keptPeaks.append(mainSolv13C); }
                    for (pi = 0; pi < otherKept.length; pi++) { keptPeaks.append(otherKept[pi]); }
                    spec.setPeaks(keptPeaks);
                }

                // 1H Integration: EITHER spec-guided valley-split mode OR blind Mnova auto-integration
                var normNote = "mnova_default_relative";
                var intAudit = null;
                var skippedAbsent = null;
                var skippedWater = null;
                var didInts = doAutoInts;

                if (useSpecGuided1H) {
                    var sgRes = NMRBridge.buildSpecGuidedIntegrals(spec, specProtons, refPpm, refH, solvName, specIntOverrides);
                    normNote = sgRes.norm_mode;
                    intAudit = sgRes.audit;
                    skippedAbsent = sgRes.skipped_absent;
                    skippedWater = sgRes.skipped_water_buried;
                    didInts = true;

                    // Style-1 Spec-Guided 1H Peak Filtering:
                    //   - Keep ONLY real split multiplet lines strictly inside active compound integral regions
                    //     (drops all outside impurity/grease/DCM/giant-H2O peak labels for 1-to-1 integral<->peak harmony!)
                    //   - For sharp singlets, keep only the 1 main apex; for multiplets, drop tiny <14% sub-shoulders.
                    var actRegs = sgRes.active_regions || [];
                    var cur1HPeaks = spec.peaks();
                    if (cur1HPeaks && actRegs.length) {
                        var solv1HKept = [];
                        var regBuckets = [];
                        for (var rbi = 0; rbi < actRegs.length; rbi++) { regBuckets.push([]); }
                        for (pi = 0; pi < cur1HPeaks.count; pi++) {
                            var p1h = new Peak(cur1HPeaks.at(pi));
                            var pt1h = NMRBridge.peakTypeName(p1h.type);
                            if (pt1h === "Solvent") {
                                solv1HKept.push(p1h);
                                continue;
                            }
                            if (pt1h !== "Compound") { continue; }
                            var d1h = p1h.delta(1);
                            for (rbi = 0; rbi < actRegs.length; rbi++) {
                                if (d1h >= actRegs[rbi].lo - 0.003 && d1h <= actRegs[rbi].hi + 0.003) {
                                    regBuckets[rbi].push({ pk: p1h, delta: d1h, inten: p1h.intensity });
                                    break;
                                }
                            }
                        }
                        var clean1HPeaks = new Peaks();
                        for (rbi = 0; rbi < regBuckets.length; rbi++) {
                            var bk = regBuckets[rbi];
                            if (!bk.length) { continue; }
                            bk.sort(function (a, b) { return b.inten - a.inten; });
                            if (actRegs[rbi].is_singlet_only) {
                                clean1HPeaks.append(bk[0].pk);
                            } else if (bk.length <= 4) {
                                var rMaxI = bk[0].inten;
                                for (var bki = 0; bki < bk.length; bki++) {
                                    if (bk[bki].inten >= rMaxI * 0.14) {
                                        clean1HPeaks.append(bk[bki].pk);
                                    }
                                }
                            } else {
                                // Complex/overlapped multiplet (>4 lines): keep up to 3-4 cleanest resolved apices to prevent SI label collision
                                var rMaxI2 = bk[0].inten;
                                var regPicked = [];
                                for (var bki2 = 0; bki2 < bk.length && regPicked.length < 4; bki2++) {
                                    if (bk[bki2].inten < rMaxI2 * 0.25) { break; }
                                    var tooCloseM = false;
                                    for (var rpi = 0; rpi < regPicked.length; rpi++) {
                                        if (Math.abs(bk[bki2].delta - regPicked[rpi].delta) < 0.006) { tooCloseM = true; break; }
                                    }
                                    if (!tooCloseM) {
                                        regPicked.push(bk[bki2]);
                                        clean1HPeaks.append(bk[bki2].pk);
                                    }
                                }
                            }
                        }
                        for (pi = 0; pi < solv1HKept.length; pi++) { clean1HPeaks.append(solv1HKept[pi]); }
                        spec.setPeaks(clean1HPeaks);
                    }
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

                // Publication-clean SI styling (preserve authentic native 13C curve lineWidth & real-instrument feel)
                if (hideTitle) { try { spec.setProperty("title.visible", false); } catch (et) {} }
                if (hide1DYAxis) { try { spec.setProperty("axes.vertical.visible", false); } catch (ey) {} }
                try { spec.setProperty("peaks.decimals", nuc === "13C" ? 1 : 2); } catch (edp) {}
                try { spec.setProperty("peaks.show", true); } catch (e1) {}
                try { spec.setProperty("integrals.show", nuc === "1H"); } catch (e2) {}
                try { spec.setProperty("multiplets.show", showMultiplets); } catch (e3) {}
                try { spec.setProperty("multiplets.integral.curve.show", showMultiplets); } catch (e4) {}
                try { spec.setProperty("multiplets.integral.label.show", showMultiplets); } catch (e5) {}

                // Compute smart SI ppm window + adaptive SNR-balanced 1D vertical zoom
                var finalPeaks = spec.peaks();
                var compShifts = [], typeCounts = {}, maxComp13CInt = 0, maxComp1HInt = 0;
                var solvRef1HZoom = (nuc === "1H") ? NMRBridge.solventRef(solvName, "1H") : null;
                if (finalPeaks) {
                    for (pi = 0; pi < finalPeaks.count; pi++) {
                        pkObj = new Peak(finalPeaks.at(pi));
                        pType = NMRBridge.peakTypeName(pkObj.type);
                        typeCounts[pType] = (typeCounts[pType] || 0) + 1;
                        if (pType === "Compound") {
                            var dVal = pkObj.delta(1);
                            compShifts.push(dVal);
                            if (nuc === "13C" && !NMRBridge.isSolvent13CPeak(dVal, solvName) && dVal > 2.0 && pkObj.intensity > maxComp13CInt) {
                                maxComp13CInt = pkObj.intensity;
                            } else if (nuc === "1H") {
                                var nearSolvH = (solvRef1HZoom !== null && Math.abs(dVal - solvRef1HZoom) <= 0.08);
                                if (!nearSolvH && dVal > 0.2 && pkObj.intensity > maxComp1HInt) {
                                    maxComp1HInt = pkObj.intensity;
                                }
                            }
                        }
                    }
                }
                // Ironclad 13C fallback: if no Compound peaks survived, measure true peak height directly from spec.real() at non-solvent specCarbons
                if (nuc === "13C" && maxComp13CInt <= 0 && specCarbons) {
                    try {
                        var nPts13 = spec.count();
                        for (var fci = 0; fci < specCarbons.length; fci++) {
                            var fdc = (typeof specCarbons[fci] === "number") ? specCarbons[fci] : Number(specCarbons[fci].dC);
                            if (!isFinite(fdc) || fdc <= 2.0 || NMRBridge.isSolvent13CPeak(fdc, solvName)) { continue; }
                            var pLo13 = Math.round(spec.unitsToUnits("ppm", "pt", fdc + 0.25, 1));
                            var pHi13 = Math.round(spec.unitsToUnits("ppm", "pt", fdc - 0.25, 1));
                            var i0 = Math.max(0, Math.min(nPts13 - 1, Math.min(pLo13, pHi13)));
                            var i1 = Math.max(0, Math.min(nPts13 - 1, Math.max(pLo13, pHi13)));
                            for (var ii13 = i0; ii13 <= i1; ii13++) {
                                var rv13 = spec.real(ii13);
                                if (rv13 > maxComp13CInt) { maxComp13CInt = rv13; }
                            }
                        }
                    } catch (eFb13) {}
                }
                var maxCompShift = compShifts.length ? Math.max.apply(null, compShifts) : (nuc === "1H" ? 8.5 : 200.0);
                if (nuc === "1H" && specProtons) {
                    for (var spi = 0; spi < specProtons.length; spi++) {
                        if (specProtons[spi].center_ppm > maxCompShift) {
                            maxCompShift = specProtons[spi].center_ppm;
                        }
                    }
                }
                if (nuc === "13C" && specCarbons) {
                    // Never clip downfield carbonyls/aldehydes/ketones from 1D 13C or 2D HMBC F1 frame!
                    for (var scz = 0; scz < specCarbons.length; scz++) {
                        var sczVal = (typeof specCarbons[scz] === "number") ? specCarbons[scz] : Number(specCarbons[scz].dC);
                        if (isFinite(sczVal) && sczVal > maxCompShift) {
                            maxCompShift = sczVal;
                        }
                    }
                }
                if (nuc === "1H") {
                    // Never clip integrated downfield NH/OH/COOH/CHO peaks (e.g. 9-15 ppm in DMSO-d6)
                    var finalIntsForZoom = spec.integrals();
                    if (finalIntsForZoom) {
                        for (var iz = 0; iz < finalIntsForZoom.count; iz++) {
                            var ivZ = new Integral(finalIntsForZoom.at(iz));
                            var hiZ = NMRBridge.num(ivZ.rangeMax(1));
                            if (hiZ !== null && hiZ <= 16.0 && hiZ > maxCompShift) {
                                maxCompShift = hiZ;
                            }
                        }
                    }
                }
                var zLow, zHigh;
                if (nuc === "1H") {
                    var baseHiH = Math.max(8.5, Math.ceil((maxCompShift + 0.7) * 2.0) / 2.0);
                    zLow = range1H ? Math.min(range1H[0], range1H[1]) : -0.3;
                    zHigh = range1H ? Math.max(range1H[0], range1H[1]) : (baseHiH + 0.25);
                    if (!docRanges.h) {
                        docRanges.h = range1H ? { lo: zLow, hi: zHigh } : { lo: -0.2, hi: baseHiH };
                    }
                } else {
                    var baseHiC = Math.min(230.0, Math.max(150.0, Math.ceil((maxCompShift + 12.0) / 10.0) * 10.0));
                    zLow = range13C ? Math.min(range13C[0], range13C[1]) : -5.0;
                    zHigh = range13C ? Math.max(range13C[0], range13C[1]) : (baseHiC + 5.0);
                    if (!docRanges.c) {
                        docRanges.c = range13C ? { lo: zLow, hi: zHigh } : { lo: -2.0, hi: baseHiC };
                    }
                    if (!docRanges.c_hsqc && maxProtSpecC !== null) {
                        var hsqcHiC = Math.min(docRanges.c.hi, Math.ceil((maxProtSpecC + 14.0) / 10.0) * 10.0);
                        docRanges.c_hsqc = { lo: Math.max(-2.0, docRanges.c.lo), hi: Math.max(80.0, hsqcHiC) };
                    }
                }
                try { spec.horzZoom(zLow, zHigh); } catch (ez) {}
                var c13Metrics = null;
                if (nuc === "13C" && maxComp13CInt > 0) {
                    var cStats = NMRBridge.measure13CStats(spec, solvName);
                    try {
                        if (cStats && cStats.sigma > 0) {
                            var sig = cStats.sigma;
                            var snrMax = (maxComp13CInt - cStats.med) / sig;
                            // Authentic ~68% tallest compound peak height (Option B + flat Whittaker baseline),
                            // with a clean bottom margin (-4.5σ) so negative noise spikes do not clip on the X-axis
                            var yTop13C = maxComp13CInt / 0.68;
                            var yBot13C = -Math.max(maxComp13CInt * 0.06, 4.5 * sig);
                            spec.vertZoom(yBot13C, yTop13C);
                            c13Metrics = {
                                snr_max: Number(snrMax.toFixed(1)),
                                noise_band_pct: Number(((7.0 * sig) / (yTop13C - yBot13C) * 100.0).toFixed(1)),
                                peak_max_pct: Number(((maxComp13CInt / (yTop13C - yBot13C)) * 100.0).toFixed(1)),
                                whittaker_bc: Boolean(doAutoBaseline && bcAlgToUse === "Whittaker")
                            };
                        } else {
                            spec.vertZoom(-maxComp13CInt * 0.08, maxComp13CInt / 0.68);
                        }
                    } catch (evc) {
                        try { spec.fitToHighestCompound(); } catch (ef) {}
                    }
                } else if (nuc === "1H" && maxComp1HInt > 0) {
                    // Measure true 1H global maximum directly from spec.real() (avoids relying on undocumented properties)
                    var maxAll1H = maxComp1HInt;
                    try {
                        var nPts1H = spec.count();
                        var st1H = Math.max(1, Math.floor(nPts1H / 8192));
                        for (var k1h = 0; k1h < nPts1H; k1h += st1H) {
                            var v1h = spec.real(k1h);
                            if (v1h > maxAll1H) { maxAll1H = v1h; }
                        }
                    } catch (em1h) {}
                    if (maxAll1H > maxComp1HInt * 2.2) {
                        // Dilute 1H with giant HOD/solvent/MeOH: scale compound signals cleanly to ~70% height
                        // with clean bottom margin (-14%) so integral numbers sit cleanly below the baseline.
                        try {
                            spec.vertZoom(-maxComp1HInt * 0.14, maxComp1HInt / 0.70);
                        } catch (evh) {
                            try { spec.fitToHighestCompound(); } catch (efh) {}
                        }
                    } else {
                        try { spec.fitToHighestCompound(); } catch (ef1h) { try { spec.fitToHeight(); } catch (ef2h) {} }
                    }
                } else {
                    try { spec.fitToHighestCompound(); } catch (ef1) { try { spec.fitToHeight(); } catch (ef2) {} }
                }
                spec.update();
                if (nuc === "1H" && !clean1HSpec) { clean1HSpec = spec; }
                if (nuc === "13C" && !NMRBridge.isDept1D(spec) && !clean13CSpec) { clean13CSpec = spec; }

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
                processedPages.push({ idx: p, page: p + 1, nuc: nuc, dim: 1 });
                var spEntry = {
                    page: p + 1,
                    title: NMRBridge.text(spec.title),
                    nuc: nuc,
                    exp: expType,
                    mhz: NMRBridge.displayFreq(nuc, NMRBridge.num(spec.frequency(1))),
                    solv: solvName,
                    auto_ref_applied: doAutoRef,
                    solvent_offset_before_ppm: solvCheckBefore ? solvCheckBefore.offset : null,
                    solvent_offset_after_ppm: solvCheckAfter ? solvCheckAfter.offset : null,
                    ref_shift_applied_ppm: appliedShiftInfo ? appliedShiftInfo.shift : null,
                    did_peaks: doPeaks,
                    did_integrals: didInts,
                    norm_mode: nuc === "1H" ? normNote : "n/a",
                    zoom_ppm: [zLow, zHigh],
                    peak_types: typeCounts,
                    compound_peaks_ppm: roundedShifts,
                    integrals_hi_lo_H: intSummary
                };
                if (typeof spec13CMatchWarn !== "undefined" && spec13CMatchWarn) { spEntry.spec_13c_warning = spec13CMatchWarn; }
                if (c13Metrics) { spEntry.c13_metrics = c13Metrics; }
                if (savedMults.length) { spEntry.saved_multiplets = savedMults; }
                if (intAudit) { spEntry.integral_audit = intAudit; }
                if (skippedAbsent && skippedAbsent.length) { spEntry.skipped_absent_exchangeable = skippedAbsent; }
                if (skippedWater && skippedWater.length) { spEntry.skipped_water_buried = skippedWater; }
                processed.push(spEntry);
            }
        }

        // Second pass: publication-clean SI styling for 2D spectra (hide title, KEEP F1 vertical ppm axis,
        // NEVER auto-integrate or auto-peak-pick 2D, and match F2/F1 zoom directly to compound's 1D 1H/13C ranges)
        if (include2D) {
            for (var p2 = 0; p2 < pages.length; p2++) {
                var items2 = pages[p2].itemsByName("NMR Spectrum");
                var addedPage2 = false;
                for (var j2 = 0; j2 < items2.length; j2++) {
                    var sp2 = new NMRSpectrum(items2[j2]);
                    if (!sp2.isValid() || sp2.dimCount !== 2) { continue; }

                    var tag2 = classify2DTag(sp2);
                    // Gentle 2D processing:
                    //   - For raw Bruker HSQC: ensure clean absorptive 2D phase (Regions2D)
                    //   - For phase-sensitive 2D (HSQC/NOESY/ROESY/TOCSY) lacking baseline correction: Whittaker on F1/F2
                    //     (eliminates t1 streaks cleanly WITHOUT creating polynomial waves; NEVER apply to magnitude COSY/HMBC!)
                    var isPhaseSens2D = (tag2 === "HSQC" || tag2 === "NOESY" || tag2 === "ROESY" || tag2 === "TOCSY");
                    var bc2dApplied = false;
                    try {
                        var pr2 = new NMRProcessing(sp2.proc);
                        var needProc2 = false;
                        if (!isMnovaInput && tag2 === "HSQC") {
                            pr2.setParameter("PC[1].Apply", true);
                            pr2.setParameter("PC[1].Method", "Regions2D");
                            pr2.setParameter("PC[2].Apply", true);
                            pr2.setParameter("PC[2].Method", "Regions2D");
                            needProc2 = true;
                        }
                        if (autoBaselineMode !== "off" && isPhaseSens2D) {
                            var bc1On = Boolean(pr2.getParameter("BC[1].Apply"));
                            var bc2On = Boolean(pr2.getParameter("BC[2].Apply"));
                            if (!bc1On) {
                                pr2.setParameter("BC[1].Apply", true);
                                pr2.setParameter("BC[1].algorithm", "Whittaker");
                                needProc2 = true;
                                bc2dApplied = true;
                            }
                            if (!bc2On) {
                                pr2.setParameter("BC[2].Apply", true);
                                pr2.setParameter("BC[2].algorithm", "Whittaker");
                                needProc2 = true;
                                bc2dApplied = true;
                            }
                        }
                        if (needProc2) {
                            sp2.process(pr2);
                        }
                    } catch (epc2) {}
                    if (hideTitle) { try { sp2.setProperty("title.visible", false); } catch (et2) {} }
                    // Normalize anomalously fat/crushed 2D contours (e.g., lineWidth=2.5, scaling=1.02) to crisp SI publication style
                    try {
                        var curLw2 = Number(sp2.getProperty("contours.lineWidth"));
                        if (!isFinite(curLw2) || curLw2 > 1.0) {
                            sp2.setProperty("contours.lineWidth", 0.65);
                        }
                        var curSc2 = Number(sp2.getProperty("contours.scaling"));
                        if (!isFinite(curSc2) || curSc2 < 1.15) {
                            sp2.setProperty("contours.scaling", 1.38);
                        }
                    } catch (ecnt2) {}

                    var nucY = NMRBridge.text(NMRBridge.safe(function () { return sp2.nucleus(1, false); }, [], "n1")).toUpperCase();
                    var nucX = NMRBridge.text(NMRBridge.safe(function () { return sp2.nucleus(2, false); }, [], "n2")).toUpperCase();
                    // Synchronize unreferenced 2D F1/F2 axes with 1D referencing shift (keeps 2D cross-peaks 100% aligned with external 1D traces!)
                    var refF1Applied = null, refF2Applied = null;
                    try {
                        var pr2Ref = new NMRProcessing(sp2.proc);
                        var ref1On = Boolean(pr2Ref.getParameter("Ref[1].Apply"));
                        var ref2On = Boolean(pr2Ref.getParameter("Ref[2].Apply"));
                        if (!ref1On) {
                            if (nucY.indexOf("13C") >= 0 && appliedRef13C) {
                                sp2.reference(1, appliedRef13C.oldPpm, appliedRef13C.newPpm);
                                refF1Applied = appliedRef13C.shift;
                            } else if (nucY.indexOf("1H") >= 0 && appliedRef1H) {
                                sp2.reference(1, appliedRef1H.oldPpm, appliedRef1H.newPpm);
                                refF1Applied = appliedRef1H.shift;
                            }
                        }
                        if (!ref2On && nucX.indexOf("1H") >= 0 && appliedRef1H) {
                            sp2.reference(2, appliedRef1H.oldPpm, appliedRef1H.newPpm);
                            refF2Applied = appliedRef1H.shift;
                        }
                    } catch (eRef2) {}
                    // Link clean external 1D spectra as F2/F1 traces (replaces jagged internal 2D noise projections!)
                    var tracesLinked = false;
                    try {
                        if (nucX.indexOf("1H") >= 0 && clean1HSpec) {
                            sp2.setTrace(2, clean1HSpec);
                            tracesLinked = true;
                        }
                        if (nucY.indexOf("13C") >= 0 && clean13CSpec) {
                            sp2.setTrace(1, clean13CSpec);
                            tracesLinked = true;
                        } else if (nucY.indexOf("1H") >= 0 && clean1HSpec) {
                            sp2.setTrace(1, clean1HSpec);
                            tracesLinked = true;
                        }
                        if (tracesLinked) { sp2.updateTraces(); }
                    } catch (etr2) {}

                    var full2 = null;
                    try { full2 = sp2.getFullScaleLimits(); } catch (ef2) {}

                    var xLo = full2 ? full2.fromX : -0.2;
                    var xHi = full2 ? full2.toX : 10.0;
                    var yLo = full2 ? full2.fromY : -0.2;
                    var yHi = full2 ? full2.toY : 10.0;

                    if (nucX.indexOf("1H") >= 0 && docRanges.h) {
                        xLo = docRanges.h.lo; xHi = docRanges.h.hi;
                    } else if (nucX.indexOf("13C") >= 0 && docRanges.c) {
                        xLo = docRanges.c.lo; xHi = docRanges.c.hi;
                    }
                    if (nucY.indexOf("1H") >= 0 && docRanges.h) {
                        yLo = docRanges.h.lo; yHi = docRanges.h.hi;
                    } else if (nucY.indexOf("13C") >= 0) {
                        if (tag2 === "HSQC" && docRanges.c_hsqc) {
                            yLo = docRanges.c_hsqc.lo; yHi = docRanges.c_hsqc.hi;
                        } else if (docRanges.c) {
                            yLo = docRanges.c.lo; yHi = docRanges.c.hi;
                        }
                    }

                    try { sp2.horzZoom(xLo, xHi); } catch (ex2) {}
                    try { sp2.vertZoom(yLo, yHi); } catch (ey2) {}
                    try { sp2.update(); } catch (eu2) {}

                    if (!addedPage2) {
                        processedPages.push({ idx: p2, page: p2 + 1, nuc: tag2, dim: 2 });
                        addedPage2 = true;
                    }
                    processed2D.push({
                        page: p2 + 1,
                        tag: tag2,
                        nuc_f2: nucX,
                        nuc_f1: nucY,
                        bc_applied: bc2dApplied,
                        ref_f1_shift_ppm: refF1Applied,
                        ref_f2_shift_ppm: refF2Applied,
                        traces_linked: tracesLinked,
                        zoom_f2: [xLo, xHi],
                        zoom_f1: [yLo, yHi]
                    });
                }
            }
        }
        processedPages.sort(function (a, b) { return a.idx - b.idx; });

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
            schema: "antigravity-nmr-analyze1d/1.6",
            engine: "mnova14-nogui",
            page_count: pages.length,
            removed_dept_pages: removedDeptPages,
            removed_duplicate_pages: removedDupPages,
            processed_pages: processedPages,
            spectra: processed,
            spectra_2d: processed2D,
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
