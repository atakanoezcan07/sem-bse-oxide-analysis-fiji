// Coating Oxide Analysis - Fiji/ImageJ macro
// Oxide area fraction, porosity and thickness of a thermal-spray coating from one SEM-BSE image.
//
// Method
//   Grey-level classes relative to the coating matrix peak (offsets after Saaedi et al., 2008):
//     pore < peak-108 <= DGC < (pore+MGC)/2 <= MGC < peak-31 <= matrix < peak+36 <= white
//   oxide area % = (DGC + MGC) pixels / all coating pixels (pores included) x 100,
//   for the whole coating and for a grid of cells.
//   The oxide threshold can start from
//     - an EDS calibration (threshold with the best correlation to an EDS oxygen map),
//     - 2 x FWHM of the matrix peak, or
//     - a fixed value,
//   and is adjusted interactively; the accepted value is the one saved.
//   Thickness: N evenly spaced vertical lines across the coating, top to bottom coating pixel.
//   Foreign particles (grit, substrate fragments) inside the coating are detected and excluded.
//
// Usage
//   1. Copy this file to Fiji.app/plugins/ and restart Fiji (Plugins > Coating Oxide Analysis).
//   2. Open an SEM-BSE image and run the macro. Optional: draw a selection first to set the coating.
//   3. Adjust the thresholds in the preview window; tick "Done" to save.
//   Batch use without dialogs:
//     runMacro(path, "oxide=31 pore=108 columns=10 rows=1 lines=20 skip=50 out=[C:/results]")
//
// Output (folder <results>/<sample>/, sample = name of the image's folder)
//   <sample>_<image>_oxide / _thickness / _scalebar / _oxide_map  .tif + .png
//   <sample>_<image>_histogram.csv
//   <results>/summary.csv, oxide_columns.csv, thickness_lines.csv  (re-running an image replaces its rows)
//
// Defaults are set for a Phenom SEM (data bar, pixel size at 1000x, EDS map export); check
// DATABAR and PX_1000X_UM below for other instruments.
// Note: the ROI Manager is cleared.
//
// Reference: J. Saaedi et al., Phase formation in a Ni-50Cr HVOF coating,
//            Surface & Coatings Technology 202 (2008) 5804-5811, doi:10.1016/j.surfcoat.2008.05.056
// License: MIT

var PORE_OFF = 108, OX_OFF = 31, WHITE_OFF = 36;   // grey levels below / above the matrix peak
var OX_FWHM = 2;                        // automatic oxide threshold = peak - OX_FWHM x FWHM
var SENS = 10;                          // +/- grey levels on the oxide threshold (reported range)
var DATABAR = 135;                      // Phenom data bar height in px (67 on 1920 px images)
var MAP_RGB = newArray(33, 217, 217);   // oxide map colour = Phenom EDS oxygen colour (#21D9D9)
var PX_1000X_UM = 0.13724;              // Phenom pixel size at 1000x (3840 px wide images)
var SMOOTH_UM = 5.0, EDGE_UM = 1.5;     // coating detection: median window, edge erosion
var METAL_RANGE = 70;                   // a 2nd metal phase (substrate) peaks within this many grey levels of the brightest
var RESIN_MIN = 0.02;                   // resin area fraction needed to pick the coating as the phase next to it
var COAT_CHOICES = newArray("Automatic (metal layer next to the mounting resin)", "Brighter metal phase", "Darker metal phase");
var lineX, lineTop, lineBot;            // thickness lines, filled by thicknessLines()
var EDS_SIGMA = 1.5;                    // smoothing in EDS points (~0.8 um ~ X-ray generation size at 15 kV)
var edsX, edsY, edsW, edsH, edsPS;      // EDS map area in the image, EDS point size (px)
var edsBest, edsBestR;                  // EDS calibration result, filled by edsCalibrate()
// Foreign particles (grit / substrate fragments) inside the coating are NOT oxide: a region darker than
// the matrix (peak - PART_DARK, median-smoothed) that is at least PART_WIDTH_UM wide, at least
// PART_MIN_UM2 large and smooth inside (grey SD <= PART_MAX_SD; oxide stringer clusters are textured,
// SD ~17-26) is removed from the coating area. Shown with a magenta outline. PART_WIDTH_UM = 0 = off.
var PART_WIDTH_UM = 4, PART_MIN_UM2 = 20, PART_MAX_SD = 15, PART_DARK = 8, PART_RIM_UM = 0.5;
var PART_LOCAL = 8, PART_RING_UM = 1.5;  // and >= PART_LOCAL grey levels darker than a ring around it
                                         // (uneven brightness would otherwise make smooth matrix a "particle")
var nPart = 0, partArea = 0, partRoi = "";

if (nImages == 0) exit("Drag and drop an SEM-BSE image into Fiji first.");
title = getTitle();
if (indexOf(title, "_Oxygen_") >= 0 || indexOf(title, " points)") >= 0)
	exit("This is the EDS map. Open the BSE image of the same mapping instead;\n"
		+ "the macro finds the oxygen map next to it.");
stem = title;
if (lastIndexOf(title, ".") > 0) stem = substring(title, 0, lastIndexOf(title, "."));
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
rel = substring(imgDir, lengthOf(root) + 1);         // sample folder, or sample/subfolder
sample = rel;
if (indexOf(rel, "/") > 0) sample = substring(rel, 0, indexOf(rel, "/"));
resDir = root + "/Fiji_results";     // default results folder
key = rel + "/" + title;

hasSel = selectionType() != -1;
if (hasSel) getSelectionCoordinates(xs, ys);

// EDS calibration: BSE image of a Phenom mapping with its oxygen map in <image>_analysis_*_map/.
edsMap = findEdsOxygenMap(imgDir, stem);
prefFile = getDirectory("imagej") + "oxide_analysis_eds_threshold.txt";

// Argument string: batch mode without dialogs.
arg = getArgument();
if (arg != "") {
	px = argValue(arg, "px", pixelSizeUm(title));
	auto = !hasSel;
	coatPhase = argString(arg, "coating");
	if (coatPhase == "") coatPhase = "auto";
	useEds = (edsMap != "") && (argValue(arg, "eds", 1) == 1);
	startFrom = "arg";
	fixedOx = OX_OFF;
	argOut = argString(arg, "out");
	if (argOut != "") resDir = argOut;
} else {
	starts = newArray("2 x FWHM of this image's matrix peak", "Fixed value (below)");
	calText = "";
	if (File.exists(prefFile)) {
		cal = split(File.openAsString(prefFile), "\n");
		calText = "EDS calibration: peak-" + cal[0] + "  (" + cal[2] + ", r=" + cal[1] + ")";
		starts = Array.concat(calText, starts);
	}
	Dialog.create("Oxide Analysis");
	Dialog.addNumber("Pixel size", pixelSizeUm(title), 5, 8, "um");
	Dialog.addCheckbox("Find coating automatically (untick = use my selection / whole image)", !hasSel);
	Dialog.addChoice("Coating is the", COAT_CHOICES, COAT_CHOICES[0]);
	Dialog.addDirectory("Save results in", resDir);
	Dialog.addMessage("(a subfolder " + sample + " is made there for the images; the tables are shared)");
	Dialog.addMessage("Oxide threshold");
	hasMap = false;
	if (edsMap != "") hasMap = true;
	if (hasMap)
		Dialog.addMessage("EDS oxygen map found for this image.");
	else
		Dialog.addMessage("No EDS oxygen map found. To calibrate, open the BSE image of an EDS mapping\n"
			+ "(not the coloured oxygen map) and run again.");
	Dialog.addCheckbox("Calibrate the oxide threshold with the EDS oxygen map (mapped area only)", hasMap);
	Dialog.addFile("EDS oxygen map (..._Oxygen_(... points).tiff)", edsMap);
	Dialog.addChoice("Otherwise start from", starts, starts[0]);
	Dialog.addNumber("Fixed value", OX_OFF, 0, 4, "grey levels below the matrix peak");
	Dialog.show();
	px = Dialog.getNumber();
	auto = Dialog.getCheckbox();
	coatPhase = "auto";
	c = Dialog.getChoice();
	if (c == COAT_CHOICES[1]) coatPhase = "bright";
	if (c == COAT_CHOICES[2]) coatPhase = "dark";
	resDir = Dialog.getString();
	useEds = Dialog.getCheckbox();
	edsMap = Dialog.getString();
	startFrom = Dialog.getChoice();
	fixedOx = Dialog.getNumber();
	if (useEds && edsMap == "") exit("Choose the EDS oxygen map (Browse), or untick 'Calibrate'.");
	if (useEds && !File.exists(edsMap)) exit("EDS oxygen map not found:\n" + edsMap);
	if (useEds) {
		mapName = File.getName(edsMap);
		if (indexOf(mapName, " points)") < 0)
			exit("This is not a Phenom EDS map (name must end in '(... points).tiff'):\n" + mapName);
	}
}
if (useEds) {
	// the map must have the same width as the mapping BSE image
	setBatchMode(true);
	open(edsMap);
	mapW = getWidth();
	close();
	setBatchMode(false);
	if (mapW != getWidth())
		exit("The oxygen map (" + mapW + " px wide) does not belong to this image (" + getWidth() + " px wide).\n"
			+ "Open the BSE image of the same mapping and run again.");
}

// images in <resDir>/<sample>/, tables in <resDir>/; an image in a subfolder of a sample gets
// <resDir>/<sample>/<subfolder>/ with its own tables
resDir = slashes(resDir);
if (endsWith(resDir, "/")) resDir = substring(resDir, 0, lengthOf(resDir) - 1);
if (!File.isDirectory(resDir)) File.makeDirectory(resDir);
if (!File.isDirectory(resDir)) exit("Cannot make the results folder:\n" + resDir);
tabDir = resDir + "/";
outDir = tabDir + sample + "/";
File.makeDirectory(outDir);
if (rel != sample) {
	outDir = outDir + File.getName(imgDir) + "/";
	tabDir = outDir;
	File.makeDirectory(outDir);
}
base = outDir + sample + "_" + stem;

// ---------------- working copy + coating (ROI 0 = eroded, for oxide; ROI 1 = full, for thickness)
setBatchMode(true);
run("Select None");
run("Duplicate...", "title=[oxide_" + title + "]");
if (bitDepth() == 16) print("Warning: " + title + " is 16-bit; converted to 8-bit with the current display range.");
if (bitDepth() != 8) run("8-bit");
bar = getHeight() - getWidth() * 9 / 16;
if (bar == DATABAR || bar == 67) {      // full Phenom image (3840 or 1920 px wide): drop the databar
	makeRectangle(0, 0, getWidth(), getHeight() - bar);
	run("Crop");
}
run("Set Scale...", "distance=1 known=" + px + " unit=um");
Overlay.remove;
work = getImageID();
if (useEds) {                           // mapped area only
	oSig = edsSignal(edsMap);
	selectImage(work);
	makeRectangle(edsX, edsY, edsW, edsH);
	run("Crop");
}

roiManager("reset");
if (auto) {
	findCoating(px, coatPhase);
} else {
	if (hasSel) makeSelection("polygon", xs, ys);
	else run("Select All");
	roiManager("add");
	roiManager("add");
}
roiManager("select", 0);
getHistogram(values, counts, 256);
peak = 1;                               // skip 0 and 255 (borders, saturation)
for (v = 1; v < 255; v++) if (counts[v] > counts[peak]) peak = v;
fwhm = peakFWHM(counts, peak);
partRoi = getDirectory("temp") + "oxide_analysis_particles.roi";
if (File.exists(partRoi)) dummy = File.delete(partRoi);
nPart = 0; partArea = 0;
if (PART_WIDTH_UM > 0 && auto) {
	excludeParticles(work, peak, px);
	selectImage(work);
	roiManager("select", 0);
	getHistogram(values, counts, 256);
}
autoOx = maxOf(3, round(OX_FWHM * fwhm));
fwhmOx = autoOx;
oxSource = "2xFWHM";
getSelectionBounds(bx, by, bw, bh);
run("Select None");
if (useEds) {
	edsCalibrate(work, oSig, peak, PORE_OFF, counts, base + "_eds_calibration.csv");
	autoOx = edsBest;
	oxSource = "EDS map (r=" + d2s(edsBestR, 2) + ")";
	File.saveString("" + edsBest + "\n" + d2s(edsBestR, 3) + "\n" + key + "\n", prefFile);
	edsImage(oSig, px, base + "_eds_oxygen");
	rows = split(File.openAsString(base + "_eds_calibration.csv"), "\n");
	offs = newArray(rows.length - 1); rs = newArray(rows.length - 1); oxs = newArray(rows.length - 1);
	for (i = 1; i < rows.length; i++) {
		c = split(rows[i], ",");
		offs[i - 1] = parseFloat(c[0]); oxs[i - 1] = parseFloat(c[1]); rs[i - 1] = parseFloat(c[2]);
	}
	Plot.create("EDS calibration - " + title, "Oxide threshold (grey levels below the matrix peak)",
		"Match with EDS O map (Pearson r)", offs, rs);
	Plot.setColor("red");
	Plot.drawLine(edsBest, 0, edsBest, edsBestR);
	Plot.setColor("black");
	Plot.addText("best match: peak-" + edsBest + "  (r = " + d2s(edsBestR, 2) + ", oxide "
		+ d2s(oxidePercent(classify(counts, peak, PORE_OFF, edsBest)), 1) + " %)", 0.35, 0.95);
	Plot.setLimits(0, 82, 0, 1);
	Plot.show();
	saveAs("PNG", base + "_eds_calibration.png");
	close();
	selectImage(oSig);
	close();
	selectImage(work);
	print("EDS calibration on " + key + ": best match with the O map at oxide threshold peak-" + edsBest
		+ " (r = " + d2s(edsBestR, 3) + ").");
} else if (startFrom == "arg") {
	if (File.exists(prefFile)) {        // saved EDS calibration
		cal = split(File.openAsString(prefFile), "\n");
		autoOx = parseInt(cal[0]);
		oxSource = "EDS calibration " + cal[2] + " (r=" + cal[1] + ")";
	}
} else if (startsWith(startFrom, "EDS")) {
	autoOx = parseInt(cal[0]);
	oxSource = "EDS calibration " + cal[2] + " (r=" + cal[1] + ")";
} else if (startsWith(startFrom, "Fixed")) {
	autoOx = round(fixedOx);
	oxSource = "fixed";
}
// leaving batch mode clears the ROI Manager: keep the coating ROIs in a temp file
roiZip = getDirectory("temp") + "oxide_analysis_coating.zip";
roiManager("save", roiZip);
setBatchMode("exit and display");
selectImage(work);
roiManager("reset");
roiManager("open", roiZip);
deleted = File.delete(roiZip);
if (useEds && arg == "") {
	open(base + "_eds_calibration.png");
	selectImage(work);
}

// ---------------- adjust loop ----------------
poreOff = PORE_OFF; oxOff = autoOx;
nCols = 10; nRows = 1; nLines = 20; minPct = 50;
done = false;
if (arg != "") {
	// oxide=eds (default) | auto (2 x FWHM) | number
	tok = argString(arg, "oxide");
	if (tok == "auto") oxOff = fwhmOx;
	else if (tok == "" || tok == "eds") oxOff = autoOx;
	else oxOff = parseFloat(tok);
	poreOff = argValue(arg, "pore", poreOff);
	nCols = argValue(arg, "columns", nCols);
	nRows = argValue(arg, "rows", nRows);
	nLines = argValue(arg, "lines", nLines);
	minPct = argValue(arg, "skip", minPct);
	done = true;
}
while (!done) {
	setBatchMode(true);
	drawPreview(peak, poreOff, oxOff, nCols, nRows, nLines, bx, by, bw, bh);
	setBatchMode(false);
	updateDisplay();
	n = classify(counts, peak, poreOff, oxOff);
	Dialog.createNonBlocking("Oxide Analysis - adjust");
	Dialog.addMessage("Matrix peak = " + peak + ", width (FWHM) = " + d2s(fwhm, 1) + " grey levels"
		+ "\nAutomatic oxide threshold = " + autoOx + "  (" + oxSource + ";  2 x FWHM would be " + fwhmOx + ").\nNow: oxide " + d2s(oxidePercent(n), 2)
		+ " area %,  pores " + d2s(100 * n[0] / sum5(n), 2) + " %\n"
		+ "Oxide = grey " + (peak - poreOff) + " to " + (peak - oxOff - 1) + "  (red/orange),  pores < "
		+ (peak - poreOff) + "  (blue)\n"
		+ "Oxide not coloured: decrease the oxide threshold. Matrix coloured: increase it.");
	if (useEds) Dialog.addMessage("EDS calibration: best match peak-" + edsBest + ", r = " + d2s(edsBestR, 2)
		+ ". The accepted threshold is saved as the calibration.");
	Dialog.addSlider("Oxide threshold (grey levels below matrix peak)", 5, 80, oxOff);
	Dialog.addSlider("Pore threshold (grey levels below matrix peak)", 40, 200, poreOff);
	Dialog.addSlider("Columns in the oxide grid", 1, 40, nCols);
	Dialog.addSlider("Rows in the oxide grid", 1, 10, nRows);
	Dialog.addSlider("Thickness lines", 1, 100, nLines);
	Dialog.addSlider("Skip cells with less coating than (% of fullest cell)", 0, 100, minPct);
	Dialog.addCheckbox("Done - save the results", false);
	Dialog.show();
	oxOff = round(Dialog.getNumber());
	poreOff = maxOf(round(Dialog.getNumber()), oxOff + 2);
	nCols = round(Dialog.getNumber());
	nRows = round(Dialog.getNumber());
	nLines = round(Dialog.getNumber());
	minPct = Dialog.getNumber();
	done = Dialog.getCheckbox();
}

// EDS calibration: save the accepted threshold
if (useEds) {
	rows = split(File.openAsString(base + "_eds_calibration.csv"), "\n");
	rAcc = edsBestR; oxAcc = 0; dBest = 1000;
	plFrom = edsBest; plTo = edsBest;   // plateau: r within 0.005 of the best
	for (i = 1; i < rows.length; i++) {
		c = split(rows[i], ",");
		t = parseFloat(c[0]);
		if (abs(t - oxOff) < dBest) { dBest = abs(t - oxOff); rAcc = parseFloat(c[2]); oxAcc = parseFloat(c[1]); }
		if (parseFloat(c[2]) >= edsBestR - 0.005) { plFrom = minOf(plFrom, t); plTo = maxOf(plTo, t); }
	}
	File.saveString("" + oxOff + "\n" + d2s(rAcc, 3) + "\n" + key + "\n" + edsBest + "\n", prefFile);
	// one row per EDS map
	writeRows(resDir + "/eds_calibrations.csv", "key,sample,image,eds_map,matrix_peak,matrix_FWHM,"
		+ "best_threshold_below_peak,best_r,plateau_from,plateau_to,chosen_threshold_below_peak,chosen_r,"
		+ "oxide_grey_from,oxide_grey_to,oxide_area_%_map_area", key,
		newArray(key + "," + sample + "," + title + "," + File.getName(edsMap) + "," + peak + "," + d2s(fwhm, 2) + ","
		+ edsBest + "," + d2s(edsBestR, 3) + "," + plFrom + "," + plTo + "," + oxOff + "," + d2s(rAcc, 3) + ","
		+ (peak - poreOff) + "," + (peak - oxOff - 1) + "," + d2s(oxAcc, 2)));
	oxSource = "EDS map - accepted (best peak-" + edsBest + " r=" + d2s(edsBestR, 2) + "; chosen r=" + d2s(rAcc, 2) + ")";
	print("EDS calibration saved: oxide threshold peak-" + oxOff + " (r = " + d2s(rAcc, 3)
		+ "; best match peak-" + edsBest + ", r = " + d2s(edsBestR, 3) + ")");
}

// ---------------- final analysis ----------------
setBatchMode(true);
selectImage(work);
drawPreview(peak, poreOff, oxOff, 0, 0, 0, bx, by, bw, bh);   // classes + outline only
n = classify(counts, peak, poreOff, oxOff);
total = sum5(n);
oxArea = oxidePercent(n);
oxMin = oxidePercent(classify(counts, peak, poreOff, oxOff + SENS));
oxMax = oxidePercent(classify(counts, peak, poreOff, maxOf(1, oxOff - SENS)));

// oxide grid: coating AND rectangle; pass 1 counts, pass 2 draws the kept cells
cw = bw / nCols; ch = bh / nRows;
nCells = nCols * nRows;
cellN = newArray(nCells * 5);
cellTotal = newArray(nCells);
for (k = 0; k < nCells; k++) {
	if (!cellSelection(k, nCols, cw, ch, bx, by)) continue;
	getHistogram(values, h, 256);
	m = classify(h, peak, poreOff, oxOff);
	for (i = 0; i < 5; i++) cellN[5 * k + i] = m[i];
	cellTotal[k] = sum5(m);
	removeTemp();
}
Array.getStatistics(cellTotal, dummy, maxCell);
colRows = newArray(0);
cellOx = newArray(0);
setFont("SansSerif", maxOf(12, round(getHeight() / 40)), "bold");
setColor("yellow");
for (k = 0; k < nCells; k++) {
	if (cellTotal[k] == 0 || cellTotal[k] < minPct / 100 * maxCell) continue;
	m = Array.slice(cellN, 5 * k, 5 * k + 5);
	ox = oxidePercent(m);
	cellOx = Array.concat(cellOx, ox);
	c = k % nCols; r = floor(k / nCols);
	Overlay.drawString("" + (k + 1), bx + c * cw + 8, by + r * ch + getHeight() / 30);
	colRows = Array.concat(colRows, key + "," + sample + "," + title + "," + (k + 1) + ","
		+ (c + 1) + "," + (r + 1) + "," + d2s((bx + c * cw) * px, 1) + ","
		+ d2s((bx + (c + 1) * cw) * px, 1) + "," + d2s(cellTotal[k] * px * px, 0) + ","
		+ d2s(100 * m[0] / cellTotal[k], 2) + "," + d2s(ox, 2));
}
drawGrid(nCols, nRows, bx, by, bw, bh);
run("Select None");
Overlay.drawLabels(false);
writeRows(tabDir + "oxide_columns.csv", "key,sample,image,cell,column,row,x_from_um,x_to_um,"
	+ "coating_area_um2,pore_area_%,oxide_area_%", key, colRows);
nUsed = cellOx.length;
oxMean = 0; oxSD = 0;
if (nUsed > 0) Array.getStatistics(cellOx, mn, mx, oxMean, oxSD);
if (isNaN(oxSD)) oxSD = 0;

// thickness
thicknessLines(nLines, bx, bw);
H = getHeight();
thick = newArray(0);
lineRows = newArray(0);
nEdge = 0;
for (i = 0; i < nLines; i++) {
	if (lineTop[i] < 0) continue;
	t = (lineBot[i] - lineTop[i] + 1) * px;
	thick = Array.concat(thick, t);
	note = "";
	if (lineTop[i] == 0 || lineBot[i] == H - 1) { note = "coating reaches image edge"; nEdge++; }
	lineRows = Array.concat(lineRows, key + "," + sample + "," + title + "," + (i + 1) + ","
		+ d2s(lineX[i] * px, 1) + "," + d2s(t, 2) + "," + note);
}
writeRows(tabDir + "thickness_lines.csv", "key,sample,image,line,x_um,thickness_um,note", key, lineRows);
tMean = 0; tSD = 0; tMin = 0; tMax = 0;
if (thick.length > 0) Array.getStatistics(thick, tMin, tMax, tMean, tSD);
if (isNaN(tSD)) tSD = 0;

// images: oxide (work), scale bar only, thickness
selectImage(work);
run("Duplicate...", "title=scalebar");
Overlay.remove;
sbImg = getImageID();
run("Duplicate...", "title=thickness");
thickImg = getImageID();

selectImage(work);
addScaleBar();
saveFlat(work, base + "_oxide");

// oxide map: counted oxide in the EDS oxygen colour on black
selectImage(sbImg);
W = getWidth(); H = getHeight();
hasOx = oxideSelection(peak, peak - poreOff, peak - oxOff - 1);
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
saveFlat(mapImg, base + "_oxide_map");
close();

selectImage(sbImg);
addScaleBar();
saveFlat(sbImg, base + "_scalebar");
close();

selectImage(thickImg);
roiManager("select", 1);
Overlay.addSelection("green", 3);
run("Select None");
setFont("SansSerif", maxOf(12, round(getHeight() / 50)), "bold");
setColor("magenta");
for (i = 0; i < nLines; i++) {
	if (lineTop[i] < 0) continue;
	makeLine(lineX[i], lineTop[i], lineX[i], lineBot[i]);
	Overlay.addSelection("magenta", maxOf(2, round(getHeight() / 500)));
	Overlay.drawString("" + (i + 1), lineX[i] + 4, maxOf(lineTop[i] - 6, getHeight() / 50));
}
run("Select None");
Overlay.drawLabels(false);
addScaleBar();
saveFlat(thickImg, base + "_thickness");
close();

roiManager("reset");
selectImage(work);
setBatchMode(false);

// summary.csv: one row per image
hist = "grey_level,pixels";
for (v = 0; v < 256; v++) hist = hist + "\n" + v + "," + counts[v];
File.saveString(hist + "\n", base + "_histogram.csv");

writeRows(tabDir + "summary.csv", "key,sample,image,pixel_um,matrix_peak,matrix_FWHM,"
	+ "oxide_threshold_below_peak,oxide_threshold_source,pore_threshold_below_peak,coating_area_um2,"
	+ "pore_area_%,DGC_area_%,MGC_area_%,oxide_area_%,oxide_area_%_min,oxide_area_%_max,"
	+ "oxide_cells,oxide_area_%_cells_mean,oxide_area_%_cells_SD,thickness_lines,"
	+ "thickness_um_mean,thickness_um_SD,thickness_um_min,thickness_um_max,particles_excluded,particle_area_um2", key,
	newArray(key + "," + sample + "," + title + "," + d2s(px, 5) + "," + peak + "," + d2s(fwhm, 2) + ","
	+ oxOff + "," + thresholdSource(oxOff, autoOx, fwhmOx, oxSource) + "," + poreOff + "," + d2s(total * px * px, 0) + ","
	+ d2s(100 * n[0] / total, 2) + "," + d2s(100 * n[1] / total, 2) + "," + d2s(100 * n[2] / total, 2) + ","
	+ d2s(oxArea, 2) + "," + d2s(oxMin, 2) + "," + d2s(oxMax, 2) + ","
	+ nUsed + "," + d2s(oxMean, 2) + "," + d2s(oxSD, 2) + "," + thick.length + ","
	+ d2s(tMean, 2) + "," + d2s(tSD, 2) + "," + d2s(tMin, 2) + "," + d2s(tMax, 2) + ","
	+ nPart + "," + d2s(partArea, 1)));
if (isOpen("summary.csv")) close("summary.csv");
Table.open(tabDir + "summary.csv");

print(sample + "/" + title + ": oxide threshold peak-" + oxOff + ", pore threshold peak-" + poreOff
	+ ": oxide " + d2s(oxArea, 2) + " area % (" + d2s(oxMin, 2) + "-" + d2s(oxMax, 2) + "), "
	+ nUsed + " cells " + d2s(oxMean, 2) + " +/- " + d2s(oxSD, 2)
	+ " %; thickness " + d2s(tMean, 1) + " +/- " + d2s(tSD, 1) + " um (" + thick.length + " lines)"
	+ "; " + nPart + " foreign particle(s) excluded (" + d2s(partArea, 1) + " um2)");
print("  Saved in " + outDir);
if (peak < 200) print("  Check this image: low matrix peak (" + peak + "), possibly scratches, resin or low contrast.");
if (nEdge > 0) print("  Thickness NOT valid on " + nEdge + " of " + thick.length
	+ " lines: the coating reaches the top or bottom of the image. Use a lower magnification for thickness.");

// ============================================================================================

// Overlay on the work image: classes inside the coating, coating outline, grid boxes and
// thickness lines (nCols = 0 skips the grid, nLines = 0 skips the lines).
function drawPreview(peak, poreOff, oxOff, nCols, nRows, nLines, bx, by, bw, bh) {
	Overlay.remove;
	pt = peak - poreOff; mt = peak - oxOff; wt = peak + WHITE_OFF; dt = round((pt + mt) / 2);
	img = getImageID();
	cls = coatOnly(peak);
	addClass(cls, img, 0, pt - 1, "#0078ff");
	addClass(cls, img, pt, dt - 1, "#c80000");
	addClass(cls, img, dt, mt - 1, "#ff9600");
	addClass(cls, img, wt, 255, "#00dcdc");
	selectImage(cls); close();
	selectImage(img);
	roiManager("select", 0);
	Overlay.addSelection("green", 3);
	run("Select None");
	if (File.exists(partRoi)) {
		open(partRoi);
		if (selectionType() != -1) Overlay.addSelection("magenta", 3);
		run("Select None");
	}
	if (nLines > 0) {
		thicknessLines(nLines, bx, bw);
		for (i = 0; i < nLines; i++) {
			if (lineTop[i] < 0) continue;
			makeLine(lineX[i], lineTop[i], lineX[i], lineBot[i]);
			Overlay.addSelection("magenta", 2);
		}
	}
	if (nCols > 0) drawGrid(nCols, nRows, bx, by, bw, bh);
	run("Select None");
	Overlay.drawLabels(false);
}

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

// x positions and top/bottom coating pixel (full coating, ROI 1) of n evenly spaced lines.
function thicknessLines(n, bx, bw) {
	lineX = newArray(n); lineTop = newArray(n); lineBot = newArray(n);
	H = getHeight();
	roiManager("select", 1);
	for (i = 0; i < n; i++) {
		x = round(bx + (i + 0.5) * bw / n);
		top = -1; bot = -1;
		for (y = 0; y < H; y++) if (Roi.contains(x, y)) { top = y; break; }
		if (top >= 0) for (y = H - 1; y >= top; y--) if (Roi.contains(x, y)) { bot = y; break; }
		lineX[i] = x; lineTop[i] = top; lineBot[i] = bot;
	}
	run("Select None");
}

// Where the oxide threshold came from, for summary.csv (no commas).
function thresholdSource(oxOff, autoOx, fwhmOx, oxSource) {
	if (oxOff == autoOx) return replace(oxSource, ",", ";");
	if (oxOff == fwhmOx) return "2xFWHM";
	return "manual";
}

// Oxygen map of a Phenom mapping image: <dir>/<stem>_analysis_*_map/*_Oxygen_*.tif(f), or "".
function findEdsOxygenMap(dir, stem) {
	list = getFileList(dir);
	for (i = 0; i < list.length; i++) {
		if (!endsWith(list[i], "/") || !startsWith(list[i], stem + "_analysis")) continue;
		sub = getFileList(dir + "/" + list[i]);
		for (j = 0; j < sub.length; j++)
			if (indexOf(sub[j], "_Oxygen_") >= 0 && (endsWith(sub[j], ".tiff") || endsWith(sub[j], ".tif")))
				return dir + "/" + list[i] + sub[j];
	}
	return "";
}

// Opens the O map and returns a 32-bit O signal image (0-255) of the mapped area inside the map
// frame. The Phenom map is the O colour blended on white with gamma 2:
// signal = 255 x ((255 - red) / (255 - red of the O colour))^2
// Sets edsX, edsY, edsW, edsH (same pixels in the BSE image) and edsPS.
function edsSignal(path) {
	open(path);
	name = getTitle();
	W = getWidth();
	s = substring(name, indexOf(name, "(") + 1, indexOf(name, " points"));
	g = split(s, "x");
	gw = parseInt(g[0]); gh = parseInt(g[1]);
	edsPS = W / gw;
	run("Split Channels");
	selectImage(name + " (green)"); close();
	selectImage(name + " (blue)"); close();
	selectImage(name + " (red)");
	top = -1;
	for (y = 0; y < W * 9 / 16 && top < 0; y++) {
		makeRectangle(0, y, W, 1);
		getStatistics(area, mean, min);
		if (min < 255) top = y;
	}
	run("Select None");
	edsX = 2 * edsPS; edsY = top + edsPS; edsW = (gw - 4) * edsPS; edsH = (gh - 3) * edsPS;
	makeRectangle(edsX, edsY, edsW, edsH);
	run("Crop");
	run("32-bit");
	run("Multiply...", "value=-1");
	run("Add...", "value=255");
	run("Multiply...", "value=" + 1 / (255 - MAP_RGB[0]));
	run("Square");                      // gamma 2
	run("Multiply...", "value=255");
	return getImageID();
}

// Tries oxide thresholds peak-4 ... peak-80 on the mapped area. For each, the oxide fraction per
// EDS point and the O signal are both smoothed to the EDS resolution and correlated over the
// coating points (ROI 0). Best = highest Pearson r -> edsBest, edsBestR; all rows -> csvPath.
function edsCalibrate(work, oSig, peak, poreOff, counts, csvPath) {
	selectImage(work);
	W = getWidth(); H = getHeight();
	// block mean over one EDS point (Bin is unreliable in batch mode)
	bin = "width=" + (W / edsPS) + " height=" + (H / edsPS) + " depth=1 average interpolation=None";
	newImage("eds_coat", "32-bit black", W, H, 1);
	roiManager("select", 0);
	run("Set...", "value=1");
	run("Select None");
	run("Size...", bin);
	nx = getWidth(); ny = getHeight();
	idx = newArray(nx * ny); n = 0;
	for (y = 0; y < ny; y++) for (x = 0; x < nx; x++) if (getPixel(x, y) == 1) { idx[n] = y * nx + x; n++; }
	idx = Array.trim(idx, n);
	close();
	selectImage(oSig);
	run("Duplicate...", "title=eds_o");
	run("Size...", bin);
	run("Set Scale...", "distance=0 known=0 unit=pixel");   // blur in EDS points, not um
	run("Gaussian Blur...", "sigma=" + EDS_SIGMA);
	o = valuesAt(idx, nx);
	close();
	out = "oxide_threshold_below_peak,oxide_area_%,r_EDS";
	edsBest = -1; edsBestR = -2;
	for (off = 4; off <= 80; off += 2) {
		selectImage(work);
		run("Duplicate...", "title=eds_t");
		run("32-bit");
		changeValues(peak - poreOff, peak - off - 1, 1000);
		changeValues(-1, 999, 0);
		changeValues(1000, 1000, 1);
		roiManager("select", 0);
		run("Make Inverse");
		run("Set...", "value=0");
		run("Select None");
		run("Size...", bin);
		run("Set Scale...", "distance=0 known=0 unit=pixel");
		run("Gaussian Blur...", "sigma=" + EDS_SIGMA);
		f = valuesAt(idx, nx);
		close();
		r = pearson(f, o);
		out = out + "\n" + off + "," + d2s(oxidePercent(classify(counts, peak, poreOff, off)), 2) + "," + d2s(r, 4);
		if (r > edsBestR) { edsBestR = r; edsBest = off; }
	}
	File.saveString(out + "\n", csvPath);
}

function valuesAt(idx, nx) {
	v = newArray(idx.length);
	for (k = 0; k < idx.length; k++) v[k] = getPixel(idx[k] % nx, floor(idx[k] / nx));
	return v;
}

function pearson(a, b) {
	Array.getStatistics(a, min, max, ma);
	Array.getStatistics(b, min, max, mb);
	sab = 0; saa = 0; sbb = 0;
	for (k = 0; k < a.length; k++) {
		da = a[k] - ma; db = b[k] - mb;
		sab += da * db; saa += da * da; sbb += db * db;
	}
	if (saa == 0 || sbb == 0) return 0;
	return sab / sqrt(saa * sbb);
}

// EDS O map of the analysed area on black in the O colour (contrast: 99.5th percentile = full),
// with scale bar, saved as <path>.tif/.png.
function edsImage(oSig, px, path) {
	selectImage(oSig);
	run("Duplicate...", "title=eds_img");
	getStatistics(area, mean, min, max);
	nBins = 1000;
	getHistogram(vals, cnt, nBins);
	total = 0; for (i = 0; i < nBins; i++) total += cnt[i];
	c = 0; p = max;
	for (i = 0; i < nBins; i++) { c += cnt[i]; if (c >= 0.995 * total) { p = vals[i]; break; } }
	setMinAndMax(0, maxOf(p, 1));
	run("8-bit");
	ch = newArray("eds_r", "eds_g", "eds_b");
	for (i = 0; i < 3; i++) {
		run("Duplicate...", "title=" + ch[i]);
		run("Multiply...", "value=" + MAP_RGB[i] / 255);
		selectImage("eds_img");
	}
	close();
	run("Merge Channels...", "c1=eds_r c2=eds_g c3=eds_b");
	run("Set Scale...", "distance=1 known=" + px + " unit=um");
	addScaleBar();
	saveFlat(getImageID(), path);
	close();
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

// Full width at half maximum of the peak, linear interpolation between grey levels.
function peakFWHM(h, peak) {
	half = h[peak] / 2;
	// no short-circuit && in the macro language: bounds check first
	lo = peak; while (lo > 0) { if (h[lo - 1] < half) break; lo--; }
	hi = peak; while (hi < 255) { if (h[hi + 1] < half) break; hi++; }
	left = lo; right = hi;
	if (lo > 0) left = lo - (h[lo] - half) / (h[lo] - h[lo - 1]);
	if (hi < 255) right = hi + (h[hi] - half) / (h[hi] - h[hi + 1]);
	return right - left;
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

// Coating phase: median at ~0.5 um/px, peaks of the grey-level histogram. The brightest peak and a
// second metal peak (within METAL_RANGE) are coating and substrate; the coating is the one whose
// largest region lies nearest the mounting resin (everything darker than the metal), or the
// larger one if there is no resin in the image. phase = "auto", "bright" or "dark".
// Largest region of that phase, holes filled. ROI Manager afterwards:
// 0 = coating eroded by EDGE_UM (oxide), 1 = full coating (thickness).
function findCoating(px, phase) {
	id = getImageID(); W = getWidth(); H = getHeight();
	step = maxOf(1, round(0.5 / px));
	run("Select None");
	run("Scale...", "x=" + (1 / step) + " y=" + (1 / step) + " interpolation=None create title=coat_small");
	run("Median...", "radius=" + maxOf(1, round(SMOOTH_UM / (px * step) / 2)));
	getHistogram(values, h, 256);
	hs = gaussSmooth(h, 3);
	Array.getStatistics(hs, mn, hmax);
	peaks = newArray(0);
	// include 255: on overexposed images the coating peak is clipped there
	for (i = 1; i < 256; i++) {
		next = 0; if (i < 255) next = hs[i + 1];
		if (hs[i] >= hs[i - 1] && hs[i] >= next && hs[i] > 0.01 * hmax) peaks = Array.concat(peaks, i);
	}
	hiPeak = peaks[peaks.length - 1];
	loPeak = -1; below = -1;            // 2nd metal peak, next darker peak (resin, pores)
	for (i = peaks.length - 2; i >= 0 && below < 0; i--) {
		if (peaks[i] >= hiPeak - 15) continue;
		if (loPeak >= 0 && peaks[i] >= loPeak - 15) continue;
		if (loPeak < 0 && peaks[i] >= hiPeak - METAL_RANGE) loPeak = peaks[i];
		else below = peaks[i];
	}
	if (loPeak < 0) {                   // one metal phase: the brightest
		lo = lowerCut(hiPeak, below); hi = 255;
		if (phase == "dark") print("Only one metal phase found (peak " + hiPeak + "): 'Darker metal phase' ignored.");
		which = "only metal phase";
	} else {
		mid = (loPeak + hiPeak) / 2;
		bLo = maxOf(mid, hiPeak - 15);  // brighter phase: bLo..255
		dLo = lowerCut(loPeak, below);  // darker phase:   dLo..bLo-1
		which = phase;
		if (phase == "auto") {
			rB = largestRegion(bLo, 255);
			rD = largestRegion(dLo, bLo - 1);
			setThreshold(0, dLo - 1);   // resin (+ pores): everything darker than the metal
			run("Create Selection");
			resetThreshold();
			resin = 0;
			if (selectionType() != -1) {
				getRawStatistics(nPix);
				resin = nPix / (getWidth() * getHeight());
				List.setMeasurements;
				rx = List.getValue("X"); ry = List.getValue("Y");
			}
			run("Select None");
			if (resin >= RESIN_MIN) {
				dB = sqrt(pow(rB[1] - rx, 2) + pow(rB[2] - ry, 2));
				dD = sqrt(pow(rD[1] - rx, 2) + pow(rD[2] - ry, 2));
				which = "dark"; if (dB <= dD) which = "bright";
				why = "nearest the mounting resin";
			} else {
				which = "dark"; if (rB[0] >= rD[0]) which = "bright";
				why = "no resin in the image: the larger one";
			}
			print("Coating = " + which + "er metal phase (" + why + "); brighter peak " + hiPeak
				+ ", darker peak " + loPeak + ". Wrong? Choose the other phase in the first dialog.");
		}
		if (which == "dark") { lo = dLo; hi = bLo - 1; } else { lo = bLo; hi = 255; }
	}
	setThreshold(lo, hi);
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

// Lower grey limit of the phase peaking at p: halfway to the next darker peak q, but at most
// 15 below p (q < 0: no darker peak).
function lowerCut(p, q) {
	if (q < 0) return p - 15;
	return maxOf((p + q) / 2, p - 15);
}

// Largest region (holes included) with grey lo..hi in the active image: [pixels, x, y centroid].
function largestRegion(lo, hi) {
	n0 = roiManager("count");
	setThreshold(lo, hi);
	run("Analyze Particles...", "size=0-Infinity include add");
	resetThreshold();
	r = newArray(0, 0, 0);
	for (i = roiManager("count") - 1; i >= n0; i--) {
		roiManager("select", i);
		getRawStatistics(nPix);
		if (nPix > r[0]) { List.setMeasurements; r = newArray(nPix, List.getValue("X"), List.getValue("Y")); }
		roiManager("delete");
	}
	run("Select None");
	return r;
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

// Pixel counts per class: pore, DGC, MGC, matrix, white.
function classify(h, peak, poreOff, oxOff) {
	pt = peak - poreOff; mt = peak - oxOff; wt = peak + WHITE_OFF; dt = round((pt + mt) / 2);
	n = newArray(0, 0, 0, 0, 0);
	for (v = 0; v < 256; v++) {
		if (v < pt) n[0] += h[v];
		else if (v < dt) n[1] += h[v];
		else if (v < mt) n[2] += h[v];
		else if (v < wt) n[3] += h[v];
		else n[4] += h[v];
	}
	return n;
}

function sum5(n) {
	return n[0] + n[1] + n[2] + n[3] + n[4];
}

// Oxide (DGC + MGC) as % of all coating pixels, pores included.
function oxidePercent(n) {
	t = sum5(n);
	if (t == 0) return 0;
	return 100 * (n[1] + n[2]) / t;
}

// Pixels lo..hi inside the coating as the last ROI Manager entry; false if there are none.
function oxideSelection(peak, lo, hi) {
	img = getImageID();
	cls = coatOnly(peak);
	setThreshold(maxOf(lo, 0), minOf(hi, 255));
	run("Create Selection");
	resetThreshold();
	ok = selectionType() != -1;
	if (ok) roiManager("add");
	run("Select None");
	close();
	selectImage(img);
	return ok;
}

// Copy of the current image with every pixel outside the coating (ROI 0) set to the matrix peak, which
// is in no class, so classes can be thresholded directly. Returns the copy's ID.
function coatOnly(peak) {
	img = getImageID();
	W = getWidth(); H = getHeight();
	run("Select None");
	run("Duplicate...", "title=coatonly");
	run("Remove Overlay");
	c = getImageID();
	newImage("coatonly_mask", "8-bit black", W, H, 1);
	m = getImageID();
	roiManager("select", 0);
	setColor(255);
	fill();
	run("Select None");
	setThreshold(0, 0);
	run("Create Selection");          // outside the coating
	resetThreshold();
	hasOut = selectionType() != -1;
	selectImage(c);
	if (hasOut) {
		run("Restore Selection");
		setColor(peak);
		fill();
		run("Select None");
	}
	selectImage(m); close();
	selectImage(c);
	return c;
}

// Overlay the pixels lo..hi of the coating-only copy cls onto image img.
function addClass(cls, img, lo, hi, colour) {
	if (hi < lo || hi < 0 || lo > 255) return;
	selectImage(cls);
	run("Select None");
	setThreshold(maxOf(lo, 0), minOf(hi, 255));
	run("Create Selection");
	resetThreshold();
	has = selectionType() != -1;
	selectImage(img);
	if (has) {
		run("Restore Selection");
		Overlay.addSelection("", 0, colour);
	}
	run("Select None");
}

// Grid: vertical column borders drawn only where the coating is (ROI 0), plus row borders.
function drawGrid(nCols, nRows, bx, by, bw, bh) {
	H = getHeight();
	roiManager("select", 0);
	xs = newArray(0); ts = newArray(0); bs = newArray(0);
	for (c = 0; c <= nCols; c++) {
		x = minOf(round(bx + c * bw / nCols), bx + bw - 1);
		top = -1; bot = -1;
		for (y = 0; y < H; y++) if (Roi.contains(x, y)) { top = y; break; }
		if (top >= 0) for (y = H - 1; y >= top; y--) if (Roi.contains(x, y)) { bot = y; break; }
		xs = Array.concat(xs, x); ts = Array.concat(ts, top); bs = Array.concat(bs, bot);
	}
	run("Select None");
	for (c = 0; c < xs.length; c++) {
		if (ts[c] < 0) continue;
		makeLine(xs[c], ts[c], xs[c], bs[c]);
		Overlay.addSelection("yellow", 2);
	}
	for (r = 1; r < nRows; r++) {
		makeLine(bx, round(by + r * bh / nRows), bx + bw, round(by + r * bh / nRows));
		Overlay.addSelection("yellow", 2);
	}
	run("Select None");
}

// Foreign particles: see PART_* at the top. Removes them from ROI 0 (keeps ROI 1 for thickness),
// sets nPart / partArea and saves their outline to partRoi.
function excludeParticles(work, peak, px) {
	selectImage(work);
	W = getWidth(); H = getHeight();
	newImage("coatmask", "8-bit black", W, H, 1);
	cm = getImageID();
	roiManager("select", 0);
	setColor(255);
	fill();
	run("Select None");
	selectImage(work);
	run("Select None");
	run("Duplicate...", "title=partcand");
	pc = getImageID();
	run("Median...", "radius=" + maxOf(1, round(0.4 / px)));
	setThreshold(0, peak - PART_DARK);
	run("Convert to Mask");
	if (is("Inverting LUT")) run("Invert LUT");        // pixel value 255 = candidate
	r = maxOf(1, round(PART_WIDTH_UM / 2 / px));
	run("Minimum...", "radius=" + r);                   // opening: only regions >= PART_WIDTH_UM wide stay
	run("Maximum...", "radius=" + r);
	imageCalculator("AND", "partcand", "coatmask");
	run("Set Scale...", "distance=1 known=" + px + " unit=um");
	newImage("partmask", "8-bit black", W, H, 1);
	pm = getImageID();
	selectImage(pc);
	setThreshold(255, 255);
	n0 = roiManager("count");
	run("Analyze Particles...", "size=" + PART_MIN_UM2 + "-Infinity add");
	resetThreshold();
	n1 = roiManager("count");
	shrink = maxOf(1, round(0.3 / px));
	for (i = n0; i < n1; i++) {
		selectImage(work);
		roiManager("select", i);
		run("Enlarge...", "enlarge=-" + shrink + " pixel");
		if (selectionType() == -1) continue;
		getStatistics(a, mean, mn, mx, sd);
		med = getValue("Median");
		if (sd > PART_MAX_SD || peak - med >= PORE_OFF) continue;   // textured = oxide cluster; black = pore
		roiManager("select", i);                       // local contrast: particle vs. a ring around it
		getStatistics(aIn, mIn);
		run("Enlarge...", "enlarge=" + maxOf(1, round(PART_RING_UM / px)) + " pixel");
		getStatistics(aBig, mBig);
		if (aBig <= aIn) continue;
		mRing = (mBig * aBig - mIn * aIn) / (aBig - aIn);
		if (mRing - mIn < PART_LOCAL) continue;
		nPart++;
		selectImage(pm);
		roiManager("select", i);
		setColor(255);
		fill();
	}
	while (roiManager("count") > n0) { roiManager("select", roiManager("count") - 1); roiManager("delete"); }
	if (nPart > 0) {
		selectImage(pm);
		run("Select None");
		run("Maximum...", "radius=" + maxOf(1, round(PART_RIM_UM / px)));   // include the particle rim
		imageCalculator("AND", "partmask", "coatmask");
		getHistogram(values, hp, 256);
		partArea = hp[255] * px * px;
		setThreshold(255, 255);
		run("Create Selection");
		resetThreshold();
		if (selectionType() != -1) saveAs("Selection", partRoi);
		run("Select None");
		imageCalculator("Subtract", "coatmask", "partmask");
		selectImage(cm);
		setThreshold(255, 255);
		run("Create Selection");
		resetThreshold();
		if (selectionType() != -1) {        // ROI 0 := coating without particles (order stays 0, 1)
			roiManager("add");
			roiManager("select", 0); roiManager("delete");
			roiManager("select", 0); roiManager("add");
			roiManager("select", 0); roiManager("delete");
		}
		run("Select None");
	}
	selectImage(pc); close();
	selectImage(pm); close();
	selectImage(cm); close();
	selectImage(work);
}

// Forward slashes in paths (Windows).
function slashes(path) {
	if (path == 0 || path == "") return "";
	return replace(path, "\\\\", "/");
}
