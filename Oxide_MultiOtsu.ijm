// Oxide MultiOtsu - Fiji/ImageJ macro
// Oxide area fraction of SEM-BSE images by 3-class multi-Otsu, without manually chosen thresholds.
// Open an image in Fiji, run the macro, press OK.
//
// Everything is automatic:
//   - Phenom info bar cropped, pixel size from the calibration or the "1000x_..." file name
//   - coating found automatically (same method as Coating_Oxide_Analysis.ijm), or a drawn selection
//   - thresholds by multi-Otsu on the coating histogram: pore < t1 <= oxide < t2 <= matrix
//     Bright contamination (e.g. W-bearing particles, >= matrix peak + 36) is kept out of the
//     Otsu search and reported as "white". Grey level 0 (borders) is also left out of the search.
//   - Histogram weighting "log" (default) = Otsu on log(1 + counts). The textbook ("linear") Otsu
//     splits the big matrix peak when oxide and pores are only a few % of the coating.
//   oxide area % = oxide pixels / all coating pixels (pores included) x 100, as in Coating_Oxide_Analysis.ijm.
//   The thresholds are also written as grey levels below the matrix peak, for comparison with
//   an EDS calibration or the Saaedi et al. (2008) offsets.
//
// Uncertainty at oxide edges (summary columns):
//   oxide_area_%_thr_min/max   thresholds moved +/- SENS grey levels
//   oxide_area_%_erode/dilate  oxide mask shrunk / grown by 1 pixel (pixel mixing at the edges)
//   oxide_area_%_cells_mean/SD grid of columns over the coating (same thresholds in every cell)
//
// Tick "Analyse ALL images in this image's folder" to run every image of the sample at once.
// After every run the thresholds of all images in multiotsu_summary.csv AT THE SAME MAGNIFICATION are
// compared and unusual images are flagged (|z| > 2, robust median/MAD z > 3.5, saturation, low matrix
// peak). Dense images (pores < 0.5 %) only get a note in flag_reason.
//
// Saved in  Fiji_results\<sample>\  (same folders as Coating_Oxide_Analysis.ijm, files end in _multiotsu):
//   <sample>_<image>_multiotsu.tif/.png             pores blue, oxide orange, white cyan, grid yellow
//   <sample>_<image>_multiotsu_oxide_map.tif/.png   black, counted oxide only, in the EDS oxygen colour
//   <sample>_<image>_multiotsu_histogram.png        coating histogram with the thresholds
// and in  Fiji_results\ :
//   multiotsu_summary.csv   one row per image (re-running an image replaces its row) + flags
//   multiotsu_columns.csv   one row per grid cell
//
// Install once: copy this file to Fiji.app/plugins/ and restart Fiji -> Plugins > Oxide MultiOtsu.
// Without dialog (batch): runMacro(path, "image=[/path/img.tiff] all=1 out=[/path/Fiji_results]")
// Note: the ROI Manager is cleared.

var WHITE_OFF = 36;                     // bright contamination: >= matrix peak + 36 (as Coating_Oxide_Analysis.ijm)
var SENS = 5;                           // +/- grey levels on both oxide thresholds (reported range)
var DATABAR = 135;                      // Phenom info bar at the bottom (pixels; 67 on 1920 px images)
var MAP_RGB = newArray(33, 217, 217);   // oxide map colour = Phenom EDS oxygen colour (#21D9D9)
var PX_1000X_UM = 0.13724;              // Phenom pixel size at 1000x (3840 px wide images)
var SMOOTH_UM = 5.0, EDGE_UM = 1.5;     // coating detection: median window, edge erosion
var N_COLS = 10, N_ROWS = 1, MIN_PCT = 50;   // oxide grid; skip cells with less coating than 50 % of the fullest
var Z_LIMIT = 2, ROBUST_Z_LIMIT = 3.5;  // flags on the thresholds
var LOW_PORE = 0.5, SAT_PCT = 0.5;      // flags: pore area % below, saturated pixels % above
var WEIGHTING = "log";
var resDir, lastBase, selX, selY;

arg = getArgument();
argImg = "";
if (arg != "") argImg = argString(arg, "image");
if (argImg != "") open(argImg);
if (nImages == 0) exit("Drag and drop an SEM-BSE image into Fiji first.");
title = getTitle();
if (isEdsMap(title)) exit("This is an EDS map. Open the BSE image instead.");
imgDir = getDirectory("image");
if (imgDir == "") imgDir = getDirectory("Image not saved yet: choose its sample folder");
imgDir = replace(imgDir, "\\\\", "/");
if (endsWith(imgDir, "/")) imgDir = substring(imgDir, 0, lengthOf(imgDir) - 1);
root = slashes(File.getParent(imgDir));
d = root;
while (lengthOf(d) > 3) {
	if (File.isDirectory(d + "/Fiji_results")) { root = d; d = ""; }
	else d = slashes(File.getParent(d));
}
resDir = root + "/Fiji_results";

hasSel = selectionType() != -1;
if (hasSel) getSelectionCoordinates(selX, selY);

if (arg != "") {
	px = argValue(arg, "px", pixelSizeUm(title));
	auto = !hasSel;
	doAll = argValue(arg, "all", 0) == 1;
	argOut = argString(arg, "out");
	if (argOut != "") resDir = argOut;
	argW = argString(arg, "weighting");
	if (argW != "") WEIGHTING = argW;
} else {
	Dialog.create("Oxide Analysis - multi-Otsu");
	Dialog.addNumber("Pixel size", pixelSizeUm(title), 5, 8, "um");
	Dialog.addCheckbox("Find coating automatically (untick = use my selection / whole image)", !hasSel);
	Dialog.addCheckbox("Analyse ALL images in this image's folder (each with its own pixel size)", false);
	Dialog.addDirectory("Save results in", resDir);
	Dialog.addChoice("Histogram weighting", newArray("log", "linear"), WEIGHTING);
	Dialog.addMessage("log: finds small phases (oxide / pores of a few %).  linear: textbook Otsu,\n"
		+ "tends to split the matrix peak when oxide and pores are small. Use the same for all images.");
	Dialog.show();
	px = Dialog.getNumber();
	auto = Dialog.getCheckbox();
	doAll = Dialog.getCheckbox();
	resDir = Dialog.getString();
	WEIGHTING = Dialog.getChoice();
}
resDir = slashes(resDir);
if (endsWith(resDir, "/")) resDir = substring(resDir, 0, lengthOf(resDir) - 1);
if (!File.isDirectory(resDir)) File.makeDirectory(resDir);
if (!File.isDirectory(resDir)) exit("Cannot make the results folder:\n" + resDir);

setBatchMode(true);
if (doAll) {
	list = getFileList(imgDir + "/");
	nDone = 0;
	for (i = 0; i < list.length; i++) {
		if (!isImageFile(list[i]) || isEdsMap(list[i])) continue;
		open(imgDir + "/" + list[i]);
		id = getImageID();
		tabDir = analyse(id, pixelSizeUm(getTitle()), auto, false, imgDir, root);
		selectImage(id);
		close();
		nDone++;
	}
	print(nDone + " images analysed.");
} else {
	tabDir = analyse(getImageID(), px, auto, hasSel, imgDir, root);
}
updateFlags(tabDir + "multiotsu_summary.csv");
setBatchMode(false);

if (arg == "") {
	if (!doAll) open(lastBase + "_multiotsu.png");
	if (isOpen("multiotsu_summary.csv")) close("multiotsu_summary.csv");
	Table.open(tabDir + "multiotsu_summary.csv");
}

// ============================================================================================

// Analyse one image (id) and return the folder of its tables.
function analyse(id, px, auto, useSel, imgDir, root) {
	selectImage(id);
	title = getTitle();
	stem = title;
	if (lastIndexOf(title, ".") > 0) stem = substring(title, 0, lastIndexOf(title, "."));
	rel = substring(imgDir, lengthOf(root) + 1);     // sample folder, or sample/subfolder
	sample = rel;
	if (indexOf(rel, "/") > 0) sample = substring(rel, 0, indexOf(rel, "/"));
	key = rel + "/" + title;
	tabDir = resDir + "/";
	outDir = tabDir + sample + "/";
	File.makeDirectory(outDir);
	if (rel != sample) {
		outDir = outDir + File.getName(imgDir) + "/";
		tabDir = outDir;
		File.makeDirectory(outDir);
	}
	base = outDir + sample + "_" + stem;
	lastBase = base;

	// working copy, info bar off, coating (ROI 0 = eroded coating, ROI 1 = full coating)
	run("Select None");
	run("Duplicate...", "title=[multiotsu_" + title + "]");
	if (bitDepth() == 16) print("Warning: " + title + " is 16-bit; converted to 8-bit with the current display range.");
	if (bitDepth() != 8) run("8-bit");
	bar = getHeight() - getWidth() * 9 / 16;
	if (bar == DATABAR || bar == 67) {
		makeRectangle(0, 0, getWidth(), getHeight() - bar);
		run("Crop");
	}
	run("Set Scale...", "distance=1 known=" + px + " unit=um");
	Overlay.remove;
	work = getImageID();
	roiManager("reset");
	if (auto) {
		findCoating(px);
	} else {
		if (useSel) makeSelection("polygon", selX, selY);
		else run("Select All");
		roiManager("add");
		roiManager("add");
	}
	roiManager("select", 0);
	getHistogram(values, counts, 256);
	getSelectionBounds(bx, by, bw, bh);
	run("Select None");

	// multi-Otsu on the coating histogram (without 0, saturation and bright contamination)
	peak = 1;
	for (v = 1; v < 255; v++) if (counts[v] > counts[peak]) peak = v;
	wt = minOf(peak + WHITE_OFF, 255);
	h = newArray(256);
	for (v = 1; v < wt; v++) h[v] = counts[v];
	t = multiOtsu3(h, WEIGHTING);
	t1 = t[0]; t2 = t[1];

	pore = sumRange(counts, 0, t1 - 1);
	oxide = sumRange(counts, t1, t2 - 1);
	matrix = sumRange(counts, t2, wt - 1);
	white = sumRange(counts, wt, 255);
	total = pore + oxide + matrix + white;
	oxPct = 100 * oxide / total;
	oxMin = 100 * sumRange(counts, t1 + SENS, t2 - SENS - 1) / total;
	oxMax = 100 * sumRange(counts, maxOf(t1 - SENS, 1), minOf(t2 + SENS, wt) - 1) / total;
	sat = 100 * counts[255] / total;

	// 1-pixel erosion / dilation of the oxide inside the coating (3x3 minimum / maximum of a 0/255 image;
	// no binary Erode/Dilate, so Fiji's black-background setting doesn't matter)
	setBackgroundColor(0, 0, 0);
	selectImage(work);
	run("Select None");
	run("Duplicate...", "title=ox_mask");
	run("Macro...", "code=v=255*(v>=" + t1 + "&&v<" + t2 + ")");
	maskId = getImageID();
	roiManager("select", 0);
	run("Clear Outside");
	run("Select None");
	run("Duplicate...", "title=ox_ero");
	run("Minimum...", "radius=1");
	oxEro = 100 * count255() / total;
	close();
	selectImage(maskId);
	run("Maximum...", "radius=1");
	roiManager("select", 0);
	run("Clear Outside");
	run("Select None");
	oxDil = 100 * count255() / total;
	close();

	// overlay: classes inside the coating + coating outline
	selectImage(work);
	Overlay.remove;
	addClass(0, t1 - 1, "#0078ff");
	addClass(t1, t2 - 1, "#ff9600");
	addClass(wt, 255, "#00dcdc");
	roiManager("select", 0);
	Overlay.addSelection("green", 3);
	run("Select None");

	// oxide grid: coating AND rectangle; pass 1 counts, pass 2 draws the kept cells
	cw = bw / N_COLS; ch = bh / N_ROWS;
	nCells = N_COLS * N_ROWS;
	cellOxN = newArray(nCells); cellPoreN = newArray(nCells); cellTotal = newArray(nCells);
	for (k = 0; k < nCells; k++) {
		if (!cellSelection(k, N_COLS, cw, ch, bx, by)) continue;
		getHistogram(values, hc, 256);
		cellPoreN[k] = sumRange(hc, 0, t1 - 1);
		cellOxN[k] = sumRange(hc, t1, t2 - 1);
		cellTotal[k] = sumRange(hc, 0, 255);
		removeTemp();
	}
	Array.getStatistics(cellTotal, dummy, maxCell);
	colRows = newArray(0);
	cellOx = newArray(0);
	setFont("SansSerif", maxOf(12, round(getHeight() / 40)), "bold");
	setColor("yellow");
	for (k = 0; k < nCells; k++) {
		if (cellTotal[k] == 0 || cellTotal[k] < MIN_PCT / 100 * maxCell) continue;
		ox = 100 * cellOxN[k] / cellTotal[k];
		cellOx = Array.concat(cellOx, ox);
		cellSelection(k, N_COLS, cw, ch, bx, by);
		Overlay.addSelection("yellow", 2);
		removeTemp();
		c = k % N_COLS; r = floor(k / N_COLS);
		Overlay.drawString("" + (k + 1), bx + c * cw + 8, by + r * ch + getHeight() / 30);
		colRows = Array.concat(colRows, key + "," + sample + "," + title + "," + (k + 1) + ","
			+ (c + 1) + "," + (r + 1) + "," + d2s((bx + c * cw) * px, 1) + ","
			+ d2s((bx + (c + 1) * cw) * px, 1) + "," + d2s(cellTotal[k] * px * px, 0) + ","
			+ d2s(100 * cellPoreN[k] / cellTotal[k], 2) + "," + d2s(ox, 2));
	}
	run("Select None");
	Overlay.drawLabels(false);
	writeRows(tabDir + "multiotsu_columns.csv", "key,sample,image,cell,column,row,x_from_um,x_to_um,"
		+ "coating_area_um2,pore_area_%,oxide_area_%", key, colRows);
	nUsed = cellOx.length;
	oxMean = 0; oxSD = 0;
	if (nUsed > 0) Array.getStatistics(cellOx, mn, mx, oxMean, oxSD);
	if (isNaN(oxSD)) oxSD = 0;

	// images: overlay, oxide map, histogram
	addScaleBar();
	saveFlat(work, base + "_multiotsu");

	W = getWidth(); H = getHeight();
	hasOx = oxideSelection(t1, t2 - 1);
	newImage("oxide_map", "RGB black", W, H, 1);
	mapImg = getImageID();
	run("Set Scale...", "distance=1 known=" + px + " unit=um");
	if (hasOx) {
		roiManager("select", roiManager("count") - 1);
		setForegroundColor(MAP_RGB[0], MAP_RGB[1], MAP_RGB[2]);
		run("Fill", "slice");
		roiManager("delete");
		run("Select None");
	}
	addScaleBar();
	saveFlat(mapImg, base + "_multiotsu_oxide_map");
	close();

	xs = Array.getSequence(256);
	ys = newArray(256);
	for (v = 0; v < 256; v++) ys[v] = log(1 + counts[v]) / log(10);
	Array.getStatistics(ys, mn, ymax);
	Plot.create("Histogram - " + title, "Grey level (coating)", "log10(1 + pixels)", xs, ys);
	Plot.setLimits(0, 255, 0, ymax * 1.1);
	yl = newArray(0, ymax * 1.05);
	Plot.setLineWidth(2);
	Plot.setColor("#0078ff"); Plot.add("line", newArray(t1, t1), yl);
	Plot.setColor("#ff9600"); Plot.add("line", newArray(t2, t2), yl);
	Plot.setColor("#00dcdc"); Plot.add("line", newArray(wt, wt), yl);
	Plot.setColor("black");
	Plot.addText("t1 = " + t1 + " (pore|oxide)   t2 = " + t2 + " (oxide|matrix)   white >= " + wt
		+ "   " + WEIGHTING + " Otsu   oxide " + d2s(oxPct, 2) + " %", 0.02, 0.06);
	Plot.show();
	saveAs("PNG", base + "_multiotsu_histogram.png");
	close();

	roiManager("reset");
	selectImage(work);
	close();

	writeRows(tabDir + "multiotsu_summary.csv", "key,sample,image,pixel_um,weighting,matrix_peak,"
		+ "otsu_t1,otsu_t2,pore_threshold_below_peak,oxide_threshold_below_peak,coating_area_um2,"
		+ "pore_area_%,oxide_area_%,matrix_area_%,white_area_%,oxide_area_%_thr_min,oxide_area_%_thr_max,"
		+ "oxide_area_%_erode1px,oxide_area_%_dilate1px,oxide_cells,oxide_area_%_cells_mean,"
		+ "oxide_area_%_cells_SD,saturated_%,z_t1,z_t2,robust_z_t1,robust_z_t2,flag,flag_reason", key,
		newArray(key + "," + sample + "," + title + "," + d2s(px, 5) + "," + WEIGHTING + "," + peak + ","
		+ t1 + "," + t2 + "," + (peak - t1) + "," + (peak - t2) + "," + d2s(total * px * px, 0) + ","
		+ d2s(100 * pore / total, 2) + "," + d2s(oxPct, 2) + "," + d2s(100 * matrix / total, 2) + ","
		+ d2s(100 * white / total, 2) + "," + d2s(oxMin, 2) + "," + d2s(oxMax, 2) + ","
		+ d2s(oxEro, 2) + "," + d2s(oxDil, 2) + "," + nUsed + "," + d2s(oxMean, 2) + "," + d2s(oxSD, 2) + ","
		+ d2s(sat, 3) + ",0,0,0,0,0,pending"));

	print(key + ": t1 = " + t1 + ", t2 = " + t2 + " (matrix peak " + peak + "): oxide " + d2s(oxPct, 2)
		+ " area % (thresholds +/-" + SENS + ": " + d2s(oxMin, 2) + "-" + d2s(oxMax, 2) + "; 1 px edge: "
		+ d2s(oxEro, 2) + "-" + d2s(oxDil, 2) + "), " + nUsed + " cells " + d2s(oxMean, 2) + " +/- "
		+ d2s(oxSD, 2) + " %, pores " + d2s(100 * pore / total, 2) + " %");
	return tabDir;
}

// Exhaustive 3-class Otsu: maximise sum_k w_k * mu_k^2 over (k1, k2); same thresholds as
// skimage.filters.threshold_multiotsu (class 0: v < t1, class 1: t1 <= v < t2, class 2: v >= t2).
function multiOtsu3(c, weighting) {
	nb = c.length;
	hw = newArray(nb);
	for (i = 0; i < nb; i++) {
		if (weighting == "log") hw[i] = log(1 + c[i]); else hw[i] = c[i];
	}
	P = newArray(nb); S = newArray(nb);
	P[0] = hw[0]; S[0] = 0;
	for (i = 1; i < nb; i++) { P[i] = P[i - 1] + hw[i]; S[i] = S[i - 1] + i * hw[i]; }
	T = P[nb - 1]; ST = S[nb - 1];
	best = -1; b1 = 0; b2 = 0;
	for (k1 = 0; k1 < nb - 2; k1++) {
		w0 = P[k1];
		if (w0 <= 0) continue;
		a0 = S[k1] * S[k1] / w0;
		for (k2 = k1 + 1; k2 < nb - 1; k2++) {
			w1 = P[k2] - P[k1]; w2 = T - P[k2];
			if (w1 <= 0 || w2 <= 0) continue;
			v = a0 + (S[k2] - S[k1]) * (S[k2] - S[k1]) / w1 + (ST - S[k2]) * (ST - S[k2]) / w2;
			if (v > best) { best = v; b1 = k1; b2 = k2; }
		}
	}
	return newArray(b1, b2);
}

// Compare the thresholds of all images in the summary and write z-scores and flags.
function updateFlags(path) {
	if (!File.exists(path)) return;
	lines = split(File.openAsString(path), "\n");
	header = replace(lines[0], "\r", "");
	hdr = split(header, ",");
	nBase = hdr.length - 6;
	c1 = colIndex(hdr, "otsu_t1"); c2 = colIndex(hdr, "otsu_t2"); cp = colIndex(hdr, "pore_area_%");
	cs = colIndex(hdr, "saturated_%"); ck = colIndex(hdr, "matrix_peak");
	rows = newArray(0);
	for (i = 1; i < lines.length; i++) {
		line = replace(lines[i], "\r", "");
		if (line != "") rows = Array.concat(rows, line);
	}
	n = rows.length;
	a1 = newArray(n); a2 = newArray(n); grp = newArray(n);
	for (i = 0; i < n; i++) {
		c = split(rows[i], ",");
		a1[i] = parseFloat(c[c1]); a2[i] = parseFloat(c[c2]);
		grp[i] = magGroup(c[2]);
	}
	out = header;
	nFlag = 0;
	for (i = 0; i < n; i++) {
		// compare only with images of the same magnification (the matrix brightness changes with it)
		g1 = newArray(0); g2 = newArray(0);
		for (j = 0; j < n; j++) if (grp[j] == grp[i]) { g1 = Array.concat(g1, a1[j]); g2 = Array.concat(g2, a2[j]); }
		ng = g1.length;
		Array.getStatistics(g1, mn, mx, m1, s1);
		Array.getStatistics(g2, mn, mx, m2, s2);
		if (ng < 2 || isNaN(s1)) s1 = 0;
		if (ng < 2 || isNaN(s2)) s2 = 0;
		md1 = median(g1); md2 = median(g2);
		mad1 = maxOf(madOf(g1, md1), 1); mad2 = maxOf(madOf(g2, md2), 1);   // thresholds are whole grey levels
		c = split(rows[i], ",");
		z1 = 0; z2 = 0;
		if (s1 > 0) z1 = (a1[i] - m1) / s1;
		if (s2 > 0) z2 = (a2[i] - m2) / s2;
		r1 = 0.6745 * (a1[i] - md1) / mad1;
		r2 = 0.6745 * (a2[i] - md2) / mad2;
		reason = "";
		note = "";
		if (ng < 6) note = note + "only " + ng + " images at " + grp[i] + " (z needs >= 6); ";
		if (ng >= 6 && abs(z1) > Z_LIMIT) reason = reason + "t1 z=" + d2s(z1, 1) + "; ";
		if (ng >= 6 && abs(z2) > Z_LIMIT) reason = reason + "t2 z=" + d2s(z2, 1) + "; ";
		if (ng >= 6 && abs(r1) > ROBUST_Z_LIMIT) reason = reason + "t1 robust z=" + d2s(r1, 1) + "; ";
		if (ng >= 6 && abs(r2) > ROBUST_Z_LIMIT) reason = reason + "t2 robust z=" + d2s(r2, 1) + "; ";
		if (parseFloat(c[cs]) > SAT_PCT) reason = reason + "saturated pixels - bright phase?; ";
		if (parseFloat(c[ck]) < 200) reason = reason + "low matrix peak - scratches or resin?; ";
		if (parseFloat(c[cp]) < LOW_PORE) note = note + "dense: class 0 = darkest pixels (pores or dark oxide); ";
		flag = 0;
		if (reason != "") { flag = 1; nFlag++; print("FLAG " + c[0] + ": " + reason); }
		reason = reason + note;
		if (reason == "") reason = "none";
		s = c[0];
		for (j = 1; j < nBase; j++) s = s + "," + c[j];
		out = out + "\n" + s + "," + d2s(z1, 2) + "," + d2s(z2, 2) + "," + d2s(r1, 2) + "," + d2s(r2, 2)
			+ "," + flag + "," + reason;
	}
	File.saveString(out + "\n", path);
	print(n + " image(s) in " + path + ", " + nFlag + " flagged.");
}

// Magnification from the Phenom file name ("2000x_..."), else "all".
function magGroup(name) {
	if (matches(name, "^[0-9]+x_.*")) return substring(name, 0, indexOf(name, "x_") + 1);
	return "all";
}

function colIndex(hdr, name) {
	for (i = 0; i < hdr.length; i++) if (hdr[i] == name) return i;
	exit("Column " + name + " missing in multiotsu_summary.csv (delete the old file and run again).");
}

function median(a) {
	b = Array.copy(a);
	Array.sort(b);
	m = b.length;
	if (m == 0) return 0;
	if (m % 2 == 1) return b[(m - 1) / 2];
	return (b[m / 2 - 1] + b[m / 2]) / 2;
}

function madOf(a, md) {
	b = newArray(a.length);
	for (i = 0; i < a.length; i++) b[i] = abs(a[i] - md);
	return median(b);
}

function sumRange(c, a, b) {
	if (a < 0) a = 0;
	if (b > 255) b = 255;
	s = 0;
	for (i = a; i <= b; i++) s += c[i];
	return s;
}

function count255() {
	getHistogram(v, c, 256);
	return c[255];
}

function isImageFile(name) {
	l = toLowerCase(name);
	if (endsWith(l, ".tif") || endsWith(l, ".tiff") || endsWith(l, ".png") || endsWith(l, ".jpg")
		|| endsWith(l, ".jpeg") || endsWith(l, ".bmp")) return true;
	return false;
}

function isEdsMap(name) {
	if (indexOf(name, "_Oxygen_") >= 0 || indexOf(name, " points)") >= 0) return true;
	return false;
}

// ---------- shared with Coating_Oxide_Analysis.ijm ----------

// Select cell k = coating (ROI 0) AND its rectangle; the rectangle is ROI 2 (removeTemp()).
function cellSelection(k, nCols, cw, ch, bx, by) {
	c = k % nCols; r = floor(k / nCols);
	makeRectangle(round(bx + c * cw), round(by + r * ch), round(bx + (c + 1) * cw) - round(bx + c * cw),
		round(by + (r + 1) * ch) - round(by + r * ch));
	roiManager("add");
	roiManager("select", newArray(0, 2));
	roiManager("AND");
	if (selectionType() == -1) { removeTemp(); return false; }
	return true;
}

function removeTemp() {
	while (roiManager("count") > 2) { roiManager("select", roiManager("count") - 1); roiManager("delete"); }
}

// Text after "key=" in the argument string, else "".
function argString(arg, key) {
	m = " " + arg + " ";
	i = indexOf(m, " " + key + "=");
	if (i < 0) return "";
	s = substring(m, i + lengthOf(key) + 2);
	if (startsWith(s, "[")) return substring(s, 1, indexOf(s, "]"));     // key=[value with spaces]
	return substring(s, 0, indexOf(s, " "));
}

// Number after "key=" in the argument string, else the default.
function argValue(arg, key, def) {
	m = " " + arg + " ";
	i = indexOf(m, " " + key + "=");
	if (i < 0) return def;
	s = substring(m, i + lengthOf(key) + 2);
	return parseFloat(substring(s, 0, indexOf(s, " ")));
}

// Pixel size from the image calibration, else from the "1000x_..." file name, else 1000x.
function pixelSizeUm(name) {
	getPixelSize(unit, pw, ph);
	if (unit == "um" || unit == "micron" || unit == "microns" || unit == fromCharCode(181) + "m") return pw;
	if (unit == "nm") return pw / 1000;
	if (matches(name, "^[0-9]+x_.*")) return PX_1000X_UM * 1000 / parseInt(substring(name, 0, indexOf(name, "x_")));
	print("Pixel size unknown for " + name + ": using the 1000x value; correct it in the dialog if needed.");
	return PX_1000X_UM;
}

// Coating = brightest phase: median at ~0.5 um/px, cut between the coating peak and the next
// darker peak, largest region with holes filled. ROI Manager afterwards:
// 0 = coating eroded by EDGE_UM (oxide), 1 = full coating.
function findCoating(px) {
	id = getImageID(); W = getWidth(); H = getHeight();
	step = maxOf(1, round(0.5 / px));
	run("Select None");
	run("Scale...", "x=" + (1 / step) + " y=" + (1 / step) + " interpolation=None create title=coat_small");
	run("Median...", "radius=" + maxOf(1, round(SMOOTH_UM / (px * step) / 2)));
	getHistogram(values, h, 256);
	hs = gaussSmooth(h, 3);
	Array.getStatistics(hs, mn, hmax);
	peaks = newArray(0);
	for (i = 1; i < 255; i++)
		if (hs[i] >= hs[i - 1] && hs[i] >= hs[i + 1] && hs[i] > 0.01 * hmax) peaks = Array.concat(peaks, i);
	coatPeak = peaks[peaks.length - 1];
	cut = coatPeak - 15;
	for (i = peaks.length - 1; i >= 0; i--) {
		if (peaks[i] < coatPeak - 15) { cut = maxOf((coatPeak + peaks[i]) / 2, coatPeak - 15); break; }
	}
	setThreshold(cut, 255);
	run("Convert to Mask");
	run("Size...", "width=" + W + " height=" + H + " depth=1 interpolation=None");
	setThreshold(255, 255);
	run("Analyze Particles...", "size=0-Infinity include add");
	close();
	selectImage(id);
	best = 0; bestArea = -1;
	for (i = 0; i < roiManager("count"); i++) {
		roiManager("select", i);
		getStatistics(area);
		if (area > bestArea) { bestArea = area; best = i; }
	}
	roiManager("select", best);
	erode = round(EDGE_UM / px);
	if (erode > 0) run("Enlarge...", "enlarge=-" + erode + " pixel");
	roiManager("add");                  // eroded
	roiManager("select", best);
	roiManager("add");                  // full
	for (i = roiManager("count") - 3; i >= 0; i--) { roiManager("select", i); roiManager("delete"); }
	run("Select None");
}

// Scale bar about 1/6 of the image width, rounded to 1, 2 or 5 x 10^n um, lower right.
function addScaleBar() {
	getPixelSize(unit, pw, ph);
	target = getWidth() * pw / 6;
	e = pow(10, floor(log(target) / log(10)));
	w = e;
	if (target >= 2 * e) w = 2 * e;
	if (target >= 5 * e) w = 5 * e;
	t = maxOf(4, round(getHeight() / 120));
	run("Scale Bar...", "width=" + w + " height=" + t + " thickness=" + t + " font=" + maxOf(14, round(getHeight() / 25))
		+ " color=White background=Black location=[Lower Right] horizontal bold overlay");
}

// Flatten the overlay and save as <path>.tif (keeps the um scale) and <path>.png.
function saveFlat(id, path) {
	selectImage(id);
	run("Flatten");
	saveAs("Tiff", path + ".tif");
	saveAs("PNG", path + ".png");
	close();
	selectImage(id);
}

// Rewrite the CSV at path: header, the old rows of other images, then this image's rows.
// Old rows of the same image (same key = sample/image) are dropped, so re-running replaces them.
function writeRows(path, header, key, rows) {
	out = header;
	if (File.exists(path)) {
		old = split(File.openAsString(path), "\n");
		for (i = 1; i < old.length; i++) {
			line = replace(old[i], "\r", "");
			if (line != "" && !startsWith(line, key + ",")) out = out + "\n" + line;
		}
	}
	for (i = 0; i < rows.length; i++) out = out + "\n" + rows[i];
	File.saveString(out + "\n", path);
}

function gaussSmooth(h, sigma) {
	out = newArray(h.length);
	for (i = 0; i < h.length; i++) {
		s = 0; w = 0;
		for (j = maxOf(0, i - 4 * sigma); j <= minOf(h.length - 1, i + 4 * sigma); j++) {
			g = exp(-(j - i) * (j - i) / (2 * sigma * sigma));
			s += g * h[j]; w += g;
		}
		out[i] = s / w;
	}
	return out;
}

// Pixels lo..hi inside the coating as the last ROI Manager entry; false if there are none.
function oxideSelection(lo, hi) {
	run("Select None");
	setThreshold(maxOf(lo, 0), minOf(hi, 255));
	run("Create Selection");
	resetThreshold();
	if (selectionType() == -1) return false;
	roiManager("add");
	k = roiManager("count") - 1;
	roiManager("select", newArray(0, k));
	roiManager("AND");
	ok = selectionType() != -1;
	if (ok) roiManager("add");
	roiManager("select", k);
	roiManager("delete");
	run("Select None");
	return ok;
}

// Overlay the pixels lo..hi that lie inside the coating (ROI Manager index 0).
function addClass(lo, hi, colour) {
	if (hi < lo || hi < 0 || lo > 255) return;
	run("Select None");
	setThreshold(maxOf(lo, 0), minOf(hi, 255));
	run("Create Selection");
	resetThreshold();
	if (selectionType() == -1) return;
	roiManager("add");
	k = roiManager("count") - 1;
	roiManager("select", newArray(0, k));
	roiManager("AND");
	if (selectionType() != -1) Overlay.addSelection("", 0, colour);
	roiManager("select", k);
	roiManager("delete");
	run("Select None");
}

// File.getParent gives backslashes on Windows; the macro uses / everywhere.
function slashes(path) {
	if (path == 0 || path == "") return "";
	return replace(path, "\\\\", "/");
}
