/*
 * ============================================================
 * Protein D Nuclear Distribution Analysis — FIJI Macro
 * Version 2: Visual verification at every step
 * ============================================================
 *
 * INPUT:  Multi-channel Z-stack (currently open)
 *   Channel 1: FITC  (Nuclear Speckles + BAC transgene)
 *   Channel 2: Cy5   (Protein D)
 *   Channel 3: DAPI
 *
 * PIXEL SIZE: 0.08 µm/pixel
 * BIT DEPTH:  16-bit
 *
 * This macro PAUSES at each major step so you can visually
 * inspect the result before continuing. At each pause you
 * will see a dialog — check the image, then click OK to
 * proceed or Cancel to abort.
 *
 * OUTPUT VALUES EXPLAINED (see end of script for full key):
 *   CV                  — how uneven the protein is distributed
 *   Enrichment Ratio    — fold more protein in speckles vs nucleoplasm
 *   Speckle Area Frac   — what % of nucleus is classified as speckle
 *   Radial Profile      — protein level at each distance from speckles
 *   Normalized Histogram — comparable intensity distribution across nuclei
 *   CDF                 — cumulative version of above
 */


// ===================== USER PARAMETERS =====================
nProjSlices     = 7;        // number of central slices for mean projection (1.4 µm)
pixelSize       = 0.08;     // µm per pixel

// --- Nuclear segmentation ---
dapiSigma       = 2.0;      // Gaussian blur sigma (pixels) for DAPI
dapiThresh      = "Triangle";   // auto-threshold method for nuclei
minNucArea      = 1000;     // minimum nucleus area in pixels (calibration removed internally)
//
// TROUBLESHOOTING — DAPI outline bleeds OUTSIDE the nucleus:
//   1. dapiThresh: change "Triangle" to "Otsu" (more stringent).
//      Even stricter: try "Moments" or "MaxEntropy".
//   2. dapiSigma: increase from 2.0 to 3.0 or 4.0.
//      More blur smooths bleeding edges and pulls boundary inward.
//   3. Dilate steps (in Step 2 below): comment out one or both
//      run("Dilate") lines. We added those to expand a tight outline —
//      if the outline already bleeds, dilation makes it worse.
//
// TROUBLESHOOTING — DAPI outline is TOO TIGHT / cuts into nucleus:
//   1. dapiThresh: change "Otsu" to "Triangle" (more permissive).
//   2. dapiSigma: decrease from 2.0 to 1.0 or 1.5.
//   3. Add more run("Dilate") lines in Step 2 to expand the boundary.

// --- Speckle segmentation ---
speckleSigma    = 0.5;      // slight blur on FITC before threshold
speckleThresh   = "Otsu";   // auto-threshold method for speckles
rollingBallRadius = 10;     // subtract background radius (removes diffuse nucleoplasm)
minSpArea       = 5;        // minimum speckle area in pixels (calibration removed internally)
//
// TROUBLESHOOTING — Speckles include TOO MUCH nucleoplasm (background):
//   1. rollingBallRadius: decrease from 10 to 7 or 5.
//      Smaller radius subtracts more aggressively, leaving only the
//      brightest peaks.
//   2. speckleThresh: try "Li", "MaxEntropy", or "Moments" for a
//      higher (stricter) threshold.
//   3. speckleSigma: increase slightly (0.5 to 1.0) to smooth noisy
//      signal that might pass threshold.
//
// TROUBLESHOOTING — Speckles MISS dim or small ones:
//   1. rollingBallRadius: increase from 10 to 15 or 20.
//      Larger radius preserves more of the dimmer speckle signal
//      after background subtraction.
//   2. speckleThresh: change "Otsu" to "Triangle" (lower threshold,
//      captures dimmer structures).
//   3. minSpArea: lower from 5 to 2 or 3 to let smaller speckles through.
//   4. speckleSigma: set to 0 (no blur). Even 0.5 sigma can smear
//      small speckles below threshold.

// --- Protein D tier analysis (fold-over-mean thresholds) ---
// Pixels are classified into 3 tiers based on intensity relative to nuclear mean:
//   High = pixels above foldHigh × nuclear mean (condensate cores)
//   Mid  = pixels between foldMid and foldHigh × mean (peri-speckle network)
//   Low  = pixels below foldMid × mean (diffuse nucleoplasmic pool)
// Thresholds are normalized to each nucleus's own mean, so comparable across nuclei.
// AREAS ARE FREE TO CHANGE — this detects condensate formation/growth/dissolution.
foldHigh        = 2.0;      // pixels above 2× mean = High (condensate)
foldMid         = 1.3;      // pixels between 1.3× and 2× mean = Mid (network)
                            // pixels below 1.3× mean = Low (diffuse)
//
// ADJUSTING THRESHOLDS:
//   Run on a few representative images, check the visual overlays (CHECK_05a/b/c).
//   If High captures too much: raise foldHigh (e.g., 2.5).
//   If High misses obvious condensates: lower foldHigh (e.g., 1.7).
//   If Mid captures too much nucleoplasm: raise foldMid (e.g., 1.5).
//   If Mid misses network signal: lower foldMid (e.g., 1.1).

// --- Radial profile (in pixels — calibration is removed internally) ---
// Convert to µm in the output CSV using pixelSize
maxDist         = 60;       // max distance from speckle edge in pixels (~4.8 µm)
distBin         = 2;        // bin width in pixels (~0.16 µm)

// --- Histogram ---
nHistBins       = 100;      // number of bins for normalized histogram
// ===========================================================


// ===================== INITIALIZATION ======================
requires("1.53f");
run("Set Measurements...", "area mean standard min max redirect=None decimal=4");
if (roiManager("count") > 0) roiManager("reset");
if (nImages == 0) exit("No image open. Please open your Z-stack first.");

outputDir = getDirectory("Select output folder for results");

original = getTitle();
getDimensions(imgW, imgH, nCh, nZ, nT);
if (nCh < 3) exit("Expected at least 3 channels, found " + nCh + ".");

// --- Dialog: Channel assignment + Z-projection settings ---
chOptions = newArray("1", "2", "3", "4", "5");
Dialog.create("Settings");
Dialog.addMessage("=== CHANNEL ASSIGNMENT ===\n"
    + "Your image has " + nCh + " channels.\n"
    + "Assign which channel number corresponds to each signal:");
Dialog.addChoice("Speckles / FITC channel:", chOptions, "1");
Dialog.addChoice("Protein D / Cy5 channel:", chOptions, "2");
Dialog.addChoice("DAPI channel:", chOptions, "3");
Dialog.addMessage("\n=== Z-PROJECTION ===");
Dialog.addNumber("Central Z-slice:", round(nZ / 2));
Dialog.addNumber("Number of slices to project:", nProjSlices);
Dialog.show();

chFITC_num  = parseInt(Dialog.getChoice());
chProtD_num = parseInt(Dialog.getChoice());
chDAPI_num  = parseInt(Dialog.getChoice());
centralZ    = Dialog.getNumber();
nProjSlices = Dialog.getNumber();

// Validate: no duplicates
if (chFITC_num == chProtD_num || chFITC_num == chDAPI_num || chProtD_num == chDAPI_num) {
    exit("Error: Each signal must be assigned to a different channel number.");
}

halfZ  = floor(nProjSlices / 2);
zStart = maxOf(1, centralZ - halfZ);
zEnd   = minOf(nZ, centralZ + halfZ);
actualSlices = zEnd - zStart + 1;

print("\\Clear");
print("========================================");
print("  Protein D Distribution Analysis v2");
print("========================================");
print("Image: " + original);
print("Pixel size: " + pixelSize + " µm");
print("Channel assignment: FITC=Ch" + chFITC_num
    + ", ProtD=Ch" + chProtD_num + ", DAPI=Ch" + chDAPI_num);
print("Projection: slices " + zStart + "-" + zEnd
    + " (" + actualSlices + " slices, mean)");
print("");


// ==========================================
// STEP 1: MEAN PROJECTION
// ==========================================
print("STEP 1: Mean projection...");
selectWindow(original);
run("Duplicate...", "title=_work duplicate");
run("Split Channels");

// Map user-assigned channel numbers to output names
// Split Channels creates windows named C1-_work, C2-_work, etc.
chNums    = newArray(chFITC_num, chProtD_num, chDAPI_num);
chOutput  = newArray("FITC", "ProtD", "DAPI");

for (c = 0; c < 3; c++) {
    selectWindow("C" + chNums[c] + "-_work");
    if (nZ > 1) {
        run("Z Project...", "start=" + zStart + " stop=" + zEnd
            + " projection=[Average Intensity]");
    } else {
        run("Duplicate...", "title=_proj_temp");
    }
    rename(chOutput[c]);
    selectWindow("C" + chNums[c] + "-_work");
    close();
}

// Close any extra channels not assigned
for (c = 1; c <= nCh; c++) {
    if (c != chFITC_num && c != chProtD_num && c != chDAPI_num) {
        if (isOpen("C" + c + "-_work")) {
            selectWindow("C" + c + "-_work");
            close();
        }
    }
}

// --- VISUAL CHECK 1: Show all 3 projected channels ---
selectWindow("DAPI");
run("Enhance Contrast", "saturated=0.3");
selectWindow("FITC");
run("Enhance Contrast", "saturated=0.3");
selectWindow("ProtD");
run("Enhance Contrast", "saturated=0.3");

run("Tile");
waitForUser("STEP 1 — CHECK MEAN PROJECTION",
    "Three projected images are shown: DAPI, FITC, ProtD.\n"
    + "Slices " + zStart + "-" + zEnd + " were averaged.\n\n"
    + "Check:\n"
    + "  - Do the nuclei look in-focus?\n"
    + "  - Are speckles visible in FITC?\n"
    + "  - Is Protein D signal visible?\n\n"
    + "If wrong slices were selected, Cancel and re-run.\n"
    + "Otherwise click OK to continue.");

// Remove spatial calibration from working images so all
// internal operations (Analyze Particles, getStatistics,
// Distance Map) work in pixels. We convert to µm in the output.
chNames = newArray("DAPI", "FITC", "ProtD");
for (c = 0; c < 3; c++) {
    selectWindow(chNames[c]);
    run("Properties...", "pixel_width=1 pixel_height=1 voxel_depth=1 unit=pixel");
}


// ==========================================
// STEP 2: NUCLEAR SEGMENTATION FROM DAPI
// ==========================================
print("STEP 2: Nuclear segmentation...");
selectWindow("DAPI");
run("Duplicate...", "title=_dapi_seg");
run("Gaussian Blur...", "sigma=" + dapiSigma);
setAutoThreshold(dapiThresh + " dark");
setOption("BlackBackground", true);  // ensures nucleus=white, background=black
run("Convert to Mask");
run("Fill Holes");
// >>> DILATE: comment out one or both lines if DAPI outline bleeds outside nucleus <<<
// >>> Add more run("Dilate") lines if outline is too tight <<<
run("Dilate");  // expand mask by ~1 pixel (0.08 µm)
run("Dilate");  // expand mask by ~1 more pixel (total ~0.16 µm)
run("Watershed");

// Get nuclear ROIs
run("Analyze Particles...", "size=" + minNucArea + "-Infinity show=Nothing clear add");
selectWindow("_dapi_seg");
rename("DAPI_Mask");

nNuc = roiManager("count");
print("  Nuclei detected: " + nNuc);
if (nNuc == 0) exit("No nuclei found. Adjust dapiThresh or minNucArea.");

// --- VISUAL CHECK 2a: Show binary mask next to DAPI ---
selectWindow("DAPI");
run("Enhance Contrast", "saturated=0.3");
run("Tile");
waitForUser("STEP 2a — CHECK DAPI MASK",
    "Left: DAPI projected image.\n"
    + "Right: Binary nuclear mask (DAPI_Mask).\n\n"
    + "Check:\n"
    + "  - Does the white region cover the full nucleus?\n"
    + "  - Are there holes inside nuclei? (bad)\n"
    + "  - Does it bleed outside the nuclear boundary? (bad)\n"
    + "  - If touching nuclei: did watershed separate them?\n\n"
    + "If mask is too small: lower dapiSigma or try 'Triangle' threshold.\n"
    + "If mask bleeds out: raise dapiSigma or try 'Moments' threshold.\n\n"
    + "Click OK to see outlines overlaid on DAPI.");

// --- VISUAL CHECK 2b: Outlines overlaid on DAPI ---
selectWindow("DAPI");
run("Duplicate...", "title=DAPI_with_outlines");
run("RGB Color");
setForegroundColor(255, 255, 0);  // yellow outlines
for (i = 0; i < nNuc; i++) {
    roiManager("select", i);
    run("Draw");
}
run("Select None");

// Save this as a verification image
saveAs("PNG", outputDir + "CHECK_01_Nuclear_Outlines_on_DAPI.png");
rename("CHECK_Nuclear_Outlines");
run("Tile");
waitForUser("STEP 2b — NUCLEAR OUTLINES ON DAPI",
    "Yellow outlines show detected nuclear boundaries.\n"
    + nNuc + " nuclei detected.\n\n"
    + "Check:\n"
    + "  - Does each outline trace the real nuclear edge?\n"
    + "  - Are any nuclei missed?\n"
    + "  - Are any non-nuclear objects falsely detected?\n\n"
    + "This image has been saved as:\n"
    + "  CHECK_01_Nuclear_Outlines_on_DAPI.png\n\n"
    + "Click OK to continue to speckle segmentation.");


// ==========================================
// STEP 3: SPECKLE SEGMENTATION
// ==========================================
print("STEP 3: Speckle segmentation...");

selectWindow("FITC");
run("Duplicate...", "title=_fitc_for_sp");

if (speckleSigma > 0) {
    run("Gaussian Blur...", "sigma=" + speckleSigma);
}

// Subtract diffuse nucleoplasmic background so only sharp
// speckle peaks remain — this is what makes Otsu work
run("Subtract Background...", "rolling=" + rollingBallRadius);

// Threshold speckles
setAutoThreshold(speckleThresh + " dark");
setOption("BlackBackground", true);
run("Convert to Mask");

// Clear outside nuclei on the mask
if (nNuc > 1) {
    indexes = newArray(nNuc);
    for (i = 0; i < nNuc; i++) indexes[i] = i;
    roiManager("select", indexes);
    roiManager("combine");
} else {
    roiManager("select", 0);
}
run("Make Inverse");
if (selectionType() != -1) {
    run("Set...", "value=0");
}
run("Select None");

run("Analyze Particles...", "size=" + minSpArea + "-Infinity show=Masks");
rename("SpeckleMask");
selectWindow("_fitc_for_sp");
close();

// --- VISUAL CHECK 3a: Show speckle mask next to FITC ---
selectWindow("FITC");
run("Enhance Contrast", "saturated=0.3");
run("Tile");
waitForUser("STEP 3a — CHECK SPECKLE MASK",
    "Compare FITC (left) with SpeckleMask (right).\n\n"
    + "Check:\n"
    + "  - Do white regions in the mask match bright speckles in FITC?\n"
    + "  - Are speckles captured without too much nucleoplasm included?\n"
    + "  - The BAC transgene locus will appear as one bright spot\n"
    + "    in the mask — this is expected and has minimal impact.\n\n"
    + "If too much nucleoplasm is included:\n"
    + "  Try 'Triangle', 'Li', or 'MaxEntropy' for speckleThresh.\n"
    + "If speckles are missed:\n"
    + "  Try 'Huang' or 'Mean' for speckleThresh.\n\n"
    + "Click OK to see speckle outlines on FITC.");

// --- VISUAL CHECK 3b: Speckle outlines on FITC ---
selectWindow("FITC");
run("Duplicate...", "title=FITC_with_speckles");
run("Enhance Contrast", "saturated=0.3");
run("RGB Color");

// Draw speckle outlines in cyan
selectWindow("SpeckleMask");
run("Duplicate...", "title=_sp_outlines_temp");
setThreshold(128, 255);
run("Create Selection");
if (selectionType() != -1) {
    selectWindow("FITC_with_speckles");
    run("Restore Selection");
    setForegroundColor(0, 255, 255);  // cyan
    run("Draw");
    run("Select None");
}
selectWindow("_sp_outlines_temp");
close();

// Also draw nuclear outlines in yellow
selectWindow("FITC_with_speckles");
setForegroundColor(255, 255, 0);
for (i = 0; i < nNuc; i++) {
    roiManager("select", i);
    run("Draw");
}
run("Select None");

saveAs("PNG", outputDir + "CHECK_02_Speckle_Outlines_on_FITC.png");
rename("CHECK_Speckle_Outlines");
run("Tile");
waitForUser("STEP 3b — SPECKLE OUTLINES ON FITC",
    "Yellow = nuclear boundaries. Cyan = speckle boundaries.\n\n"
    + "Check:\n"
    + "  - Do cyan outlines match what you'd call speckles?\n"
    + "  - Is nucleoplasm correctly excluded from cyan regions?\n\n"
    + "This image has been saved as:\n"
    + "  CHECK_02_Speckle_Outlines_on_FITC.png\n\n"
    + "Click OK to see the same overlaid on Protein D.");

// --- VISUAL CHECK 3c: Same outlines on Protein D ---
selectWindow("ProtD");
run("Duplicate...", "title=ProtD_with_outlines");
run("Enhance Contrast", "saturated=0.3");
run("RGB Color");

// Speckle outlines in cyan
selectWindow("SpeckleMask");
run("Duplicate...", "title=_sp_outlines_temp2");
setThreshold(128, 255);
run("Create Selection");
if (selectionType() != -1) {
    selectWindow("ProtD_with_outlines");
    run("Restore Selection");
    setForegroundColor(0, 255, 255);
    run("Draw");
    run("Select None");
}
selectWindow("_sp_outlines_temp2");
close();

// Nuclear outlines in yellow
selectWindow("ProtD_with_outlines");
setForegroundColor(255, 255, 0);
for (i = 0; i < nNuc; i++) {
    roiManager("select", i);
    run("Draw");
}
run("Select None");

saveAs("PNG", outputDir + "CHECK_03_Outlines_on_ProteinD.png");
rename("CHECK_ProtD_Outlines");
run("Tile");
waitForUser("STEP 3c — OUTLINES ON PROTEIN D",
    "Same outlines overlaid on Protein D channel.\n"
    + "Yellow = nucleus. Cyan = speckles.\n\n"
    + "Check:\n"
    + "  - Does Protein D accumulation match the cyan speckle regions?\n"
    + "  - Can you see peri-speckle signal extending beyond cyan outlines?\n\n"
    + "This image has been saved as:\n"
    + "  CHECK_03_Outlines_on_ProteinD.png\n\n"
    + "Click OK to begin per-nucleus measurements.");


// ==========================================
// STEP 4: PER-NUCLEUS MEASUREMENTS
// ==========================================
print("STEP 4: Per-nucleus analysis...");
print("");

// --- Build CSV headers ---
sumCSV = "Image,Nucleus,"
    + "Nuc_Area_px,Nuc_Area_um2,"
    + "Mean_ProtD_raw,StdDev_ProtD_raw,CV_ProtD,"
    + "Min_ProtD_raw,Max_ProtD_raw,"
    + "Mean_ProtD_Speckle_raw,Mean_ProtD_NonSpeckle_raw,"
    + "Enrichment_Ratio,Speckle_Area_px,Speckle_Area_um2,Speckle_Area_Fraction,"
    + "Signal_Fraction_Speckle,Signal_Fraction_NonSpeckle,"
    + "Tier_High_Threshold,Tier_Mid_Threshold,"
    + "Area_Fraction_High,Area_Fraction_Mid,Area_Fraction_Low,Area_Fraction_HighMid,"
    + "Mean_ProtD_High,Mean_ProtD_Mid,Mean_ProtD_Low,Mean_ProtD_HighMid,"
    + "Signal_Fraction_High,Signal_Fraction_Mid,Signal_Fraction_Low,Signal_Fraction_HighMid,"
    + "Ratio_High_Low,Ratio_High_Mid,Ratio_HighMid_Low,"
    + "High_vs_Speckle_Overlap,Mid_vs_Speckle_Overlap,HighMid_vs_Speckle_Overlap";

radCSV = "Image,Nucleus,"
    + "Distance_um,"
    + "Mean_ProtD_raw,Mean_ProtD_normalized,N_pixels";

hstCSV = "Image,Nucleus,"
    + "Bin_center_raw,Bin_center_normalized,"
    + "Pixel_count,Fraction_of_nucleus,CDF";


for (n = 0; n < nNuc; n++) {

    nucLabel = replace(original, ",", "_") + "," + (n + 1);
    print("--- Nucleus " + (n + 1) + "/" + nNuc + " ---");


    // ========== 4a. BASIC STATISTICS ==========
    // What this measures:
    //   Mean  = average Protein D intensity across all pixels in this nucleus
    //   StdDev = spread of intensities
    //   CV = StdDev / Mean  (unitless, 0 = perfectly uniform, higher = more uneven)

    selectWindow("ProtD");
    roiManager("select", n);
    getStatistics(nucArea, nucMean, nucMin, nucMax, nucStd);
    nucCV   = nucStd / nucMean;
    nucAreaUm = nucArea * pixelSize * pixelSize;

    print("  Area: " + nucArea + " px (" + d2s(nucAreaUm, 1) + " µm²)");
    print("  Mean ProtD: " + d2s(nucMean, 1) + "  StdDev: " + d2s(nucStd, 1));
    print("  CV: " + d2s(nucCV, 4));
    print("  Range: " + d2s(nucMin, 0) + " - " + d2s(nucMax, 0));


    // ========== 4b. SPECKLE ENRICHMENT ==========
    // What this measures:
    //   Mean in speckles vs mean outside speckles (but inside nucleus)
    //   Enrichment = speckle_mean / non-speckle_mean
    //     e.g. 3.0 means 3x more protein in speckles than nucleoplasm
    //   Speckle_Area_Fraction = what % of nucleus is speckle

    selectWindow("SpeckleMask");
    run("Duplicate...", "title=_sp_nuc");
    roiManager("select", n);
    run("Clear Outside");
    run("Select None");

    // Fix inverting LUT from Analyze Particles:
    // Raw values: speckles = 255, background = 0
    // Inverting LUT makes them DISPLAY backwards
    // Grays removes the inverting LUT so display matches raw values
    run("Grays");       // remove inverting LUT — speckles now show as white (255)

    // Explicitly zero everything outside nucleus
    // (Clear Outside with inverting LUT may have set outside to 0,
    //  which after Grays+Invert becomes 255 — same as speckles)
    roiManager("select", n);
    run("Make Inverse");
    if (selectionType() != -1) {
        run("Set...", "value=0");
    }
    run("Select None");

    setThreshold(128, 255);
    run("Create Selection");
    spExists = (selectionType() != -1);

    spMean     = NaN;
    nonspMean  = NaN;
    enrichment = NaN;
    spArea     = 0;
    spAreaUm   = 0;
    spFrac     = 0;
    sigFracSp  = NaN;
    sigFracNon = NaN;

    if (spExists) {
        selectWindow("ProtD");
        run("Restore Selection");
        getStatistics(spArea, spMean);
        spAreaUm = spArea * pixelSize * pixelSize;

        if (nucArea > spArea) {
            nonspMean  = (nucMean * nucArea - spMean * spArea) / (nucArea - spArea);
            enrichment = spMean / nonspMean;
            spFrac     = spArea / nucArea;

            // Signal fraction: what % of TOTAL protein D signal is inside speckles?
            // Total signal = sum of all pixel intensities = mean * area
            // If speckles are 10% of area but hold 30% of signal,
            // protein is strongly concentrated there.
            // If treatment shifts signal fraction from 30% to 15%,
            // protein is redistributing outward.
            totalSignal   = nucMean * nucArea;
            speckleSignal = spMean * spArea;
            sigFracSp     = speckleSignal / totalSignal;
            sigFracNon    = 1 - sigFracSp;
        }
    } else {
        print("  WARNING: No speckles detected in this nucleus.");
    }

    print("  Speckle mean ProtD: " + d2s(spMean, 1));
    print("  Non-speckle mean ProtD: " + d2s(nonspMean, 1));
    print("  Enrichment ratio: " + d2s(enrichment, 3));
    print("  Speckle area: " + spArea + " px (" + d2s(spAreaUm, 2)
        + " µm²), fraction: " + d2s(spFrac, 4));
    print("  Signal fraction in speckles: " + d2s(sigFracSp, 4)
        + "  (outside: " + d2s(sigFracNon, 4) + ")");


    // ========== 4b2. PROTEIN D THREE-TIER ANALYSIS ==========
    // What this measures:
    //   Classifies nuclear pixels into 3 tiers by fold-over-mean:
    //     High = above foldHigh × mean (condensate cores)
    //     Mid  = between foldMid and foldHigh × mean (peri-speckle network)
    //     Low  = below foldMid × mean (diffuse nucleoplasmic pool)
    //   Areas are FREE to change — this detects condensate formation,
    //   growth, or dissolution across conditions.
    //   Also measures overlap of each tier with nuclear speckles.

    // --- Calculate intensity thresholds ---
    threshHigh = nucMean * foldHigh;
    threshMid  = nucMean * foldMid;

    print("  --- Protein D three-tier analysis (fold-over-mean) ---");
    print("  Thresholds: Low < " + d2s(threshMid, 1)
        + " (" + d2s(foldMid, 1) + "x) < Mid < " + d2s(threshHigh, 1)
        + " (" + d2s(foldHigh, 1) + "x) < High");

    // --- Create working copy with outside-nucleus = NaN ---
    selectWindow("ProtD");
    run("Select None");
    run("Duplicate...", "title=_protd_tiers");
    run("32-bit");
    roiManager("select", n);
    run("Make Inverse");
    if (selectionType() != -1) {
        run("Set...", "value=NaN");
    }
    run("Select None");

    // --- HIGH tier (above foldHigh × mean) ---
    selectWindow("_protd_tiers");
    setThreshold(threshHigh, nucMax + 1);
    run("Create Selection");
    tierHighExists = (selectionType() != -1);
    areaHigh = 0; meanHigh = NaN; sigFracHigh = NaN;
    if (tierHighExists) {
        selectWindow("ProtD");
        run("Restore Selection");
        getStatistics(areaHigh, meanHigh);
        sigFracHigh = (meanHigh * areaHigh) / (nucMean * nucArea);
    }

    // --- MID tier (between foldMid and foldHigh × mean) ---
    selectWindow("_protd_tiers");
    setThreshold(threshMid, threshHigh - 0.001);
    run("Create Selection");
    tierMidExists = (selectionType() != -1);
    areaMid = 0; meanMid = NaN; sigFracMid = NaN;
    if (tierMidExists) {
        selectWindow("ProtD");
        run("Restore Selection");
        getStatistics(areaMid, meanMid);
        sigFracMid = (meanMid * areaMid) / (nucMean * nucArea);
    }

    // --- LOW tier (below foldMid × mean) ---
    selectWindow("_protd_tiers");
    setThreshold(nucMin, threshMid - 0.001);
    run("Create Selection");
    tierLowExists = (selectionType() != -1);
    areaLow = 0; meanLow = NaN; sigFracLow = NaN;
    if (tierLowExists) {
        selectWindow("ProtD");
        run("Restore Selection");
        getStatistics(areaLow, meanLow);
        sigFracLow = (meanLow * areaLow) / (nucMean * nucArea);
    }

    // --- Combined HIGH + MID ---
    selectWindow("_protd_tiers");
    setThreshold(threshMid, nucMax + 1);
    run("Create Selection");
    tierHighMidExists = (selectionType() != -1);
    areaHighMid = 0; meanHighMid = NaN; sigFracHighMid = NaN;
    if (tierHighMidExists) {
        selectWindow("ProtD");
        run("Restore Selection");
        getStatistics(areaHighMid, meanHighMid);
        sigFracHighMid = (meanHighMid * areaHighMid) / (nucMean * nucArea);
    }

    // --- Area fractions ---
    areaFracHigh = areaHigh / nucArea;
    areaFracMid  = areaMid / nucArea;
    areaFracLow  = areaLow / nucArea;
    areaFracHighMid = areaHighMid / nucArea;

    // --- Ratios ---
    ratioHighLow    = NaN;
    ratioHighMid    = NaN;
    ratioHighMidLow = NaN;
    if (!isNaN(meanLow) && meanLow > 0) {
        if (!isNaN(meanHigh)) ratioHighLow = meanHigh / meanLow;
        if (!isNaN(meanHighMid)) ratioHighMidLow = meanHighMid / meanLow;
    }
    if (!isNaN(meanMid) && meanMid > 0 && !isNaN(meanHigh)) {
        ratioHighMid = meanHigh / meanMid;
    }

    print("  High:    area=" + d2s(areaFracHigh, 4) + "  mean=" + d2s(meanHigh, 1)
        + "  signal=" + d2s(sigFracHigh, 4));
    print("  Mid:     area=" + d2s(areaFracMid, 4) + "  mean=" + d2s(meanMid, 1)
        + "  signal=" + d2s(sigFracMid, 4));
    print("  Low:     area=" + d2s(areaFracLow, 4) + "  mean=" + d2s(meanLow, 1)
        + "  signal=" + d2s(sigFracLow, 4));
    print("  Hi+Mid:  area=" + d2s(areaFracHighMid, 4) + "  mean=" + d2s(meanHighMid, 1)
        + "  signal=" + d2s(sigFracHighMid, 4));
    print("  Ratios:  High/Low=" + d2s(ratioHighLow, 3)
        + "  High/Mid=" + d2s(ratioHighMid, 3)
        + "  HiMid/Low=" + d2s(ratioHighMidLow, 3));

    // --- Speckle overlaps ---
    // High vs speckles
    overlapHigh = NaN;
    if (tierHighExists && spExists) {
        edtW2 = getWidth();
        edtH2 = getHeight();
        newImage("_ovl_high", "8-bit black", edtW2, edtH2, 1);
        selectWindow("_protd_tiers");
        setThreshold(threshHigh, nucMax + 1);
        run("Create Selection");
        selectWindow("_ovl_high");
        run("Restore Selection");
        run("Set...", "value=255");
        run("Select None");
        // AND with speckles
        selectWindow("_sp_nuc");
        setThreshold(128, 255);
        run("Create Selection");
        selectWindow("_ovl_high");
        run("Restore Selection");
        run("Make Inverse");
        if (selectionType() != -1) run("Set...", "value=0");
        run("Select None");
        setThreshold(128, 255);
        run("Create Selection");
        if (selectionType() != -1) {
            getStatistics(ovlA);
            overlapHigh = ovlA / areaHigh;
        } else {
            overlapHigh = 0;
        }
        selectWindow("_ovl_high");
        close();
    }

    // Mid vs speckles
    overlapMid = NaN;
    if (tierMidExists && spExists) {
        newImage("_ovl_mid", "8-bit black", edtW2, edtH2, 1);
        selectWindow("_protd_tiers");
        setThreshold(threshMid, threshHigh - 0.001);
        run("Create Selection");
        selectWindow("_ovl_mid");
        run("Restore Selection");
        run("Set...", "value=255");
        run("Select None");
        selectWindow("_sp_nuc");
        setThreshold(128, 255);
        run("Create Selection");
        selectWindow("_ovl_mid");
        run("Restore Selection");
        run("Make Inverse");
        if (selectionType() != -1) run("Set...", "value=0");
        run("Select None");
        setThreshold(128, 255);
        run("Create Selection");
        if (selectionType() != -1) {
            getStatistics(ovlA);
            overlapMid = ovlA / areaMid;
        } else {
            overlapMid = 0;
        }
        selectWindow("_ovl_mid");
        close();
    }

    // High+Mid vs speckles
    overlapHighMid = NaN;
    if (tierHighMidExists && spExists) {
        newImage("_ovl_hm", "8-bit black", edtW2, edtH2, 1);
        selectWindow("_protd_tiers");
        setThreshold(threshMid, nucMax + 1);
        run("Create Selection");
        selectWindow("_ovl_hm");
        run("Restore Selection");
        run("Set...", "value=255");
        run("Select None");
        selectWindow("_sp_nuc");
        setThreshold(128, 255);
        run("Create Selection");
        selectWindow("_ovl_hm");
        run("Restore Selection");
        run("Make Inverse");
        if (selectionType() != -1) run("Set...", "value=0");
        run("Select None");
        setThreshold(128, 255);
        run("Create Selection");
        if (selectionType() != -1) {
            getStatistics(ovlA);
            overlapHighMid = ovlA / areaHighMid;
        } else {
            overlapHighMid = 0;
        }
        selectWindow("_ovl_hm");
        close();
    }

    print("  Speckle overlap:  High=" + d2s(overlapHigh, 4)
        + "  Mid=" + d2s(overlapMid, 4)
        + "  Hi+Mid=" + d2s(overlapHighMid, 4));

    // --- VISUAL CHECK 4b2a: High tier on Protein D ---
    selectWindow("ProtD");
    run("Select None");
    run("Duplicate...", "title=ProtD_tier_check");
    run("Enhance Contrast", "saturated=0.3");
    run("RGB Color");

    if (tierHighExists) {
        selectWindow("_protd_tiers");
        setThreshold(threshHigh, nucMax + 1);
        run("Create Selection");
        selectWindow("ProtD_tier_check");
        run("Restore Selection");
        setForegroundColor(255, 0, 255);  // magenta = High
        run("Draw");
        run("Select None");
    }

    saveAs("PNG", outputDir + "CHECK_05a_ProtD_HighTier_Nuc" + (n+1) + ".png");
    rename("ProtD_tier_check");

    run("Tile");
    waitForUser("STEP 4b2a — PROTEIN D HIGH TIER (Nucleus " + (n+1) + "/" + nNuc + ")",
        "Magenta = High tier (above " + d2s(foldHigh, 1) + "x nuclear mean).\n\n"
        + "Check:\n"
        + "  - Do magenta outlines match the brightest ProtD accumulations?\n"
        + "  - Is the area reasonable? (currently " + d2s(areaFracHigh * 100, 1) + "% of nucleus)\n\n"
        + "High mean: " + d2s(meanHigh, 1)
        + "   Signal fraction: " + d2s(sigFracHigh, 3) + "\n\n"
        + "If too much is captured: raise foldHigh (currently " + d2s(foldHigh, 1) + ")\n"
        + "If too little: lower foldHigh\n\n"
        + "Click OK to see High + Speckles overlap.");

    // --- VISUAL CHECK 4b2b: High + Speckles ---
    // Duplicate current image (magenta only) to add cyan without affecting Mid drawing later
    selectWindow("ProtD_tier_check");
    run("Duplicate...", "title=ProtD_high_sp_check");
    if (spExists) {
        selectWindow("_sp_nuc");
        setThreshold(128, 255);
        run("Create Selection");
        selectWindow("ProtD_high_sp_check");
        run("Restore Selection");
        setForegroundColor(0, 255, 255);  // cyan = Speckles
        run("Draw");
        run("Select None");
    }

    saveAs("PNG", outputDir + "CHECK_05b_High_vs_Speckles_Nuc" + (n+1) + ".png");
    rename("CHECK_HighSp_Nuc" + (n+1));

    run("Tile");
    waitForUser("STEP 4b2b — HIGH TIER + SPECKLES (Nucleus " + (n+1) + "/" + nNuc + ")",
        "Magenta = High tier (condensate cores)\n"
        + "Cyan = Nuclear speckles (from FITC)\n\n"
        + "Check:\n"
        + "  - How much do magenta and cyan overlap?\n"
        + "  - Are there magenta regions outside cyan? (condensates not at speckles)\n"
        + "  - Are there cyan regions without magenta? (speckles without condensate)\n\n"
        + "High-speckle overlap: " + d2s(overlapHigh, 3) + "\n\n"
        + "Saved as CHECK_05b_High_vs_Speckles_Nuc" + (n+1) + ".png\n\n"
        + "Click OK to see High + Mid tiers.");

    selectWindow("CHECK_HighSp_Nuc" + (n+1));
    close();

    // --- VISUAL CHECK 4b2c: High + Mid on Protein D ---
    if (tierMidExists) {
        selectWindow("_protd_tiers");
        setThreshold(threshMid, threshHigh - 0.001);
        run("Create Selection");
        selectWindow("ProtD_tier_check");
        run("Restore Selection");
        setForegroundColor(255, 255, 0);  // yellow = Mid
        run("Draw");
        run("Select None");
    }

    saveAs("PNG", outputDir + "CHECK_05c_ProtD_HighMid_Nuc" + (n+1) + ".png");
    rename("ProtD_tier_check");

    run("Tile");
    waitForUser("STEP 4b2c — HIGH + MID TIERS (Nucleus " + (n+1) + "/" + nNuc + ")",
        "Magenta = High (above " + d2s(foldHigh, 1) + "x mean, condensate cores)\n"
        + "Yellow = Mid (" + d2s(foldMid, 1) + "x to " + d2s(foldHigh, 1) + "x mean, network)\n\n"
        + "Area fractions: High=" + d2s(areaFracHigh * 100, 1)
        + "%  Mid=" + d2s(areaFracMid * 100, 1)
        + "%  Combined=" + d2s(areaFracHighMid * 100, 1) + "%\n"
        + "Signal fractions: High=" + d2s(sigFracHigh, 3)
        + "  Mid=" + d2s(sigFracMid, 3)
        + "  Combined=" + d2s(sigFracHighMid, 3) + "\n\n"
        + "Click OK to see speckle outlines overlaid.");

    // --- VISUAL CHECK 4b2d: All tiers + speckles ---
    if (spExists) {
        selectWindow("_sp_nuc");
        setThreshold(128, 255);
        run("Create Selection");
        selectWindow("ProtD_tier_check");
        run("Restore Selection");
        setForegroundColor(0, 255, 255);  // cyan = Speckles
        run("Draw");
        run("Select None");
    }

    saveAs("PNG", outputDir + "CHECK_05d_AllTiers_vs_Speckles_Nuc" + (n+1) + ".png");
    rename("CHECK_Tiers_Nuc" + (n+1));

    run("Tile");
    waitForUser("STEP 4b2d — ALL TIERS + SPECKLES (Nucleus " + (n+1) + "/" + nNuc + ")",
        "Magenta = High (condensate cores)\n"
        + "Yellow = Mid (peri-speckle network)\n"
        + "Cyan = Nuclear speckles (from FITC)\n\n"
        + "Speckle overlaps:\n"
        + "  High:   " + d2s(overlapHigh, 3) + "\n"
        + "  Mid:    " + d2s(overlapMid, 3) + "\n"
        + "  Hi+Mid: " + d2s(overlapHighMid, 3) + "\n\n"
        + "Ratios: High/Low=" + d2s(ratioHighLow, 2)
        + "  High/Mid=" + d2s(ratioHighMid, 2)
        + "  HiMid/Low=" + d2s(ratioHighMidLow, 2) + "\n\n"
        + "Click OK to continue.");

    selectWindow("CHECK_Tiers_Nuc" + (n+1));
    close();
    selectWindow("_protd_tiers");
    close();

    // Append to summary CSV
    sumCSV += "\n" + nucLabel
        + "," + nucArea + "," + d2s(nucAreaUm, 2)
        + "," + d2s(nucMean, 4) + "," + d2s(nucStd, 4) + "," + d2s(nucCV, 6)
        + "," + d2s(nucMin, 0) + "," + d2s(nucMax, 0)
        + "," + d2s(spMean, 4) + "," + d2s(nonspMean, 4)
        + "," + d2s(enrichment, 6) + "," + spArea + "," + d2s(spAreaUm, 4)
        + "," + d2s(spFrac, 6)
        + "," + d2s(sigFracSp, 6) + "," + d2s(sigFracNon, 6)
        + "," + d2s(threshHigh, 2) + "," + d2s(threshMid, 2)
        + "," + d2s(areaFracHigh, 6) + "," + d2s(areaFracMid, 6)
        + "," + d2s(areaFracLow, 6) + "," + d2s(areaFracHighMid, 6)
        + "," + d2s(meanHigh, 4) + "," + d2s(meanMid, 4)
        + "," + d2s(meanLow, 4) + "," + d2s(meanHighMid, 4)
        + "," + d2s(sigFracHigh, 6) + "," + d2s(sigFracMid, 6)
        + "," + d2s(sigFracLow, 6) + "," + d2s(sigFracHighMid, 6)
        + "," + d2s(ratioHighLow, 6) + "," + d2s(ratioHighMid, 6)
        + "," + d2s(ratioHighMidLow, 6)
        + "," + d2s(overlapHigh, 6) + "," + d2s(overlapMid, 6)
        + "," + d2s(overlapHighMid, 6);


    // ========== 4c. DISTANCE MAP + VISUAL CHECK ==========
    // What this does:
    //   Creates a map where every pixel's value = its distance
    //   (in pixels) to the nearest speckle edge.
    //   Inside speckles = 0, right at edge = 1, far away = large number.
    //   Distances are converted to µm in the CSV output.
    //
    // NOTE: Analyze Particles creates masks with an "inverting LUT"
    //   where white-looking speckles actually have pixel value 0.
    //   To avoid confusion, we build the EDT from a fresh clean image.

    if (spExists) {
        // --- _sp_nuc already has: speckles = 255, background = 0 ---
        // (Grays LUT applied in 4b, inverting LUT removed)

        // --- Build clean EDT input image ---
        // All white (255) = will receive distance values
        // Speckles painted black (0) = seeds for distance calculation
        // This way every pixel's distance is to the nearest SPECKLE,
        // not to the nuclear edge
        selectWindow("_sp_nuc");
        run("Select None");
        edtW = getWidth();
        edtH = getHeight();
        newImage("_edt", "8-bit white", edtW, edtH, 1);

        // Paint speckles as black (seeds)
        selectWindow("_sp_nuc");
        setThreshold(128, 255);
        run("Create Selection");
        selectWindow("_edt");
        run("Restore Selection");
        run("Set...", "value=0");
        run("Select None");

        // Run distance transform
        run("Distance Map");
        run("32-bit");

        // Mask outside nucleus (set to -1 so these pixels are excluded)
        roiManager("select", n);
        run("Make Inverse");
        if (selectionType() != -1) {
            run("Set...", "value=-1");
        }
        run("Select None");

        // Also set inside-speckle pixels to 0 explicitly
        // (they should already be 0 from EDT but just to be safe)
        selectWindow("_sp_nuc");
        setThreshold(128, 255);
        run("Create Selection");
        selectWindow("_edt");
        run("Restore Selection");
        run("Set...", "value=0");
        run("Select None");

        // --- VISUAL CHECK 4: Distance map for each nucleus ---
        selectWindow("_edt");
        run("Duplicate...", "title=EDT_visual_nuc" + (n+1));
        setMinAndMax(0, maxDist);
        run("Fire");

        // Show alongside Protein D for this nucleus
        selectWindow("ProtD");
        roiManager("select", n);
        run("Duplicate...", "title=ProtD_nuc" + (n+1));
        run("Enhance Contrast", "saturated=0.3");

        run("Tile");
        waitForUser("STEP 4 — DISTANCE MAP (Nucleus " + (n+1) + "/" + nNuc + ")",
            "Left: Protein D for this nucleus.\n"
            + "Right: Distance map (Fire LUT).\n\n"
            + "In the distance map:\n"
            + "  Black = inside speckles (distance 0)\n"
            + "  Dark red/orange = close to speckles\n"
            + "  Yellow/white = far from speckles\n\n"
            + "The radial profile will measure average Protein D\n"
            + "at each color band (distance) in this map.\n\n"
            + "Check:\n"
            + "  - Do the black regions match speckle locations?\n"
            + "  - Does the gradient make spatial sense?\n\n"
            + "Click OK to continue.");

        // Save distance map
        selectWindow("EDT_visual_nuc" + (n+1));
        saveAs("PNG", outputDir + "CHECK_04_DistMap_Nuc" + (n+1) + ".png");
        close();
        selectWindow("ProtD_nuc" + (n+1));
        close();


        // ========== RADIAL PROFILE MEASUREMENT ==========
        // What this measures:
        //   For each distance ring from speckle edges:
        //     - Mean_ProtD_raw = average raw intensity at that distance
        //     - Mean_ProtD_normalized = raw / nuclear mean
        //       (1.0 = average, 2.0 = twice average, etc.)
        //     - N_pixels = how many pixels in this ring
        //       (more pixels = more reliable measurement)

        // Distance 0 = inside speckles
        // Use the speckle selection from _sp_nuc (already normalized above)
        selectWindow("_sp_nuc");
        run("Select None");
        setThreshold(128, 255);
        run("Create Selection");
        selectWindow("ProtD");
        run("Restore Selection");
        getStatistics(dA, dM);
        normM = dM / nucMean;
        radCSV += "\n" + nucLabel + ",0,"
            + d2s(dM, 4) + "," + d2s(normM, 6) + "," + dA;

        // Distance rings outward (in pixels, converted to µm in CSV)
        for (d = distBin; d <= maxDist; d += distBin) {
            dLow  = d - distBin + 0.001;
            dHigh = d - 0.001;

            selectWindow("_edt");
            run("Duplicate...", "title=_ring");
            setThreshold(dLow, dHigh);
            run("Create Selection");

            if (selectionType() != -1) {
                selectWindow("ProtD");
                run("Restore Selection");
                getStatistics(dA, dM);
                normM = dM / nucMean;
                distCenterPx = (dLow + dHigh) / 2.0;
                distCenterUm = distCenterPx * pixelSize;
                radCSV += "\n" + nucLabel
                    + "," + d2s(distCenterUm, 3)
                    + "," + d2s(dM, 4) + "," + d2s(normM, 6) + "," + dA;
            }

            selectWindow("_ring");
            close();
        }

        selectWindow("_edt");
        close();

    }  // end if spExists


    // ========== 4d. NORMALIZED HISTOGRAM + CDF ==========
    // What this measures:
    //   For each intensity bin across the nucleus:
    //     - Bin_center_raw = intensity value at center of this bin
    //     - Bin_center_normalized = raw / nuclear mean
    //       (1.0 = average intensity)
    //     - Pixel_count = number of pixels in this bin
    //     - Fraction_of_nucleus = Pixel_count / total nuclear pixels
    //       (what fraction of the nucleus has this intensity)
    //     - CDF = running sum of Fraction_of_nucleus
    //       (what fraction of the nucleus is AT OR BELOW this intensity)
    //
    //   Because x-axis is normalized to each nucleus's own mean,
    //   histograms from nuclei with raw range 38-5243 and 537-18027
    //   become directly comparable.

    selectWindow("ProtD");
    roiManager("select", n);
    getHistogram(values, counts, nHistBins, nucMin, nucMax);

    totalPx = 0;
    for (b = 0; b < nHistBins; b++) totalPx += counts[b];
    rawBinW = (nucMax - nucMin) / nHistBins;

    cumul = 0;
    for (b = 0; b < nHistBins; b++) {
        rawCenter  = values[b] + rawBinW / 2;
        normCenter = rawCenter / nucMean;
        frac = counts[b] / totalPx;
        cumul += frac;
        hstCSV += "\n" + nucLabel
            + "," + d2s(rawCenter, 2) + "," + d2s(normCenter, 6)
            + "," + counts[b] + "," + d2s(frac, 8) + "," + d2s(cumul, 8);
    }


    // ---- Cleanup per-nucleus temp ----
    selectWindow("_sp_nuc");
    close();

    print("");
}  // end nucleus loop


// ==========================================
// STEP 5: SAVE ALL RESULTS
// ==========================================
print("STEP 5: Saving results...");

f = File.open(outputDir + "ProteinD_Summary.csv");
print(f, sumCSV);
File.close(f);

f = File.open(outputDir + "ProteinD_RadialProfile.csv");
print(f, radCSV);
File.close(f);

f = File.open(outputDir + "ProteinD_Histogram.csv");
print(f, hstCSV);
File.close(f);

roiManager("save", outputDir + "Nuclear_ROIs.zip");

// --- Save parameter log ---
getDateAndTime(year, month, dayOfWeek, dayOfMonth, hour, minute, second, msec);
dateStr = "" + year + "-" + IJ.pad(month+1, 2) + "-" + IJ.pad(dayOfMonth, 2)
    + " " + IJ.pad(hour, 2) + ":" + IJ.pad(minute, 2) + ":" + IJ.pad(second, 2);

paramLog = "========================================";
paramLog += "\n  ANALYSIS PARAMETER LOG";
paramLog += "\n========================================";
paramLog += "\n";
paramLog += "\nDate/Time:              " + dateStr;
paramLog += "\nImage analyzed:         " + original;
paramLog += "\n";
paramLog += "\n--- CHANNEL ASSIGNMENT ---";
paramLog += "\nSpeckles / FITC:        Channel " + chFITC_num;
paramLog += "\nProtein D / Cy5:        Channel " + chProtD_num;
paramLog += "\nDAPI:                   Channel " + chDAPI_num;
paramLog += "\n";
paramLog += "\n--- Z-PROJECTION ---";
paramLog += "\nCentral Z-slice:        " + centralZ + " (of " + nZ + " total)";
paramLog += "\nSlices projected:       " + zStart + " to " + zEnd + " (" + actualSlices + " slices)";
paramLog += "\nProjection method:      Mean (Average Intensity)";
paramLog += "\nPixel size:             " + pixelSize + " µm/pixel";
paramLog += "\nBit depth:              16-bit";
paramLog += "\n";
paramLog += "\n--- NUCLEAR SEGMENTATION (DAPI) ---";
paramLog += "\nGaussian blur sigma:    " + dapiSigma + " pixels (" + d2s(dapiSigma * pixelSize, 3) + " µm)";
paramLog += "\nThreshold method:       " + dapiThresh;
paramLog += "\nMin nucleus area:       " + minNucArea + " pixels (" + d2s(minNucArea * pixelSize * pixelSize, 2) + " µm²)";
paramLog += "\nDilate iterations:      2";
paramLog += "\nWatershed:              Yes";
paramLog += "\nNuclei detected:        " + nNuc;
paramLog += "\n";
paramLog += "\n--- SPECKLE SEGMENTATION (FITC) ---";
paramLog += "\nGaussian blur sigma:    " + speckleSigma + " pixels (" + d2s(speckleSigma * pixelSize, 3) + " µm)";
paramLog += "\nRolling ball radius:    " + rollingBallRadius + " pixels (" + d2s(rollingBallRadius * pixelSize, 2) + " µm)";
paramLog += "\nThreshold method:       " + speckleThresh;
paramLog += "\nMin speckle area:       " + minSpArea + " pixels (" + d2s(minSpArea * pixelSize * pixelSize, 4) + " µm²)";
paramLog += "\n";
paramLog += "\n--- PROTEIN D TIER ANALYSIS ---";
paramLog += "\nMethod:                 Fold-over-mean thresholds (3 tiers)";
paramLog += "\nHigh tier:              Above " + foldHigh + "x nuclear mean";
paramLog += "\nMid tier:               Between " + foldMid + "x and " + foldHigh + "x nuclear mean";
paramLog += "\nLow tier:               Below " + foldMid + "x nuclear mean";
paramLog += "\n";
paramLog += "\n--- RADIAL PROFILE ---";
paramLog += "\nMax distance:           " + maxDist + " pixels (" + d2s(maxDist * pixelSize, 2) + " µm)";
paramLog += "\nBin width:              " + distBin + " pixels (" + d2s(distBin * pixelSize, 3) + " µm)";
paramLog += "\nNumber of bins:         " + floor(maxDist / distBin);
paramLog += "\n";
paramLog += "\n--- HISTOGRAM ---";
paramLog += "\nNumber of bins:         " + nHistBins;
paramLog += "\nNormalization:          Fold over nuclear mean";
paramLog += "\n";
paramLog += "\n--- OUTPUT FILES ---";
paramLog += "\nOutput folder:          " + outputDir;
paramLog += "\nProteinD_Summary.csv";
paramLog += "\nProteinD_RadialProfile.csv";
paramLog += "\nProteinD_Histogram.csv";
paramLog += "\nNuclear_ROIs.zip";
paramLog += "\nAnalysis_Parameters.txt (this file)";
paramLog += "\nCHECK_01_Nuclear_Outlines_on_DAPI.png";
paramLog += "\nCHECK_02_Speckle_Outlines_on_FITC.png";
paramLog += "\nCHECK_03_Outlines_on_ProteinD.png";
paramLog += "\nCHECK_04_DistMap_NucN.png (one per nucleus)";
paramLog += "\nCHECK_05a_ProtD_HighTier_NucN.png (high tier only, one per nucleus)";
paramLog += "\nCHECK_05b_High_vs_Speckles_NucN.png (high tier + speckles, one per nucleus)";
paramLog += "\nCHECK_05c_ProtD_HighMid_NucN.png (high + mid tiers, one per nucleus)";
paramLog += "\nCHECK_05d_AllTiers_vs_Speckles_NucN.png (all tiers + speckles, one per nucleus)";
paramLog += "\n";
paramLog += "\n========================================";

f = File.open(outputDir + "Analysis_Parameters.txt");
print(f, paramLog);
File.close(f);


// ==========================================
// FINAL SUMMARY
// ==========================================
print("");
print("========================================");
print("  ANALYSIS COMPLETE");
print("========================================");
print("");
print("OUTPUT FILES:");
print("");
print("1. ProteinD_Summary.csv");
print("   One row per nucleus. Columns:");
print("   - Nuc_Area_px / Nuc_Area_um2 : nucleus size");
print("   - Mean_ProtD_raw : average protein D intensity (16-bit units)");
print("   - StdDev_ProtD_raw : spread of intensities");
print("   - CV_ProtD : StdDev/Mean (0=uniform, higher=more uneven)");
print("     USE: Compare CV across conditions to see if distribution");
print("     becomes more or less heterogeneous.");
print("   - Enrichment_Ratio : speckle_mean / non-speckle_mean");
print("     USE: Higher = more concentrated in speckles.");
print("     If peri-speckle network expands, this may DECREASE");
print("     because non-speckle nucleoplasm signal rises.");
print("   - Speckle_Area_Fraction : % of nucleus that is speckle");
print("   - Signal_Fraction_Speckle : fraction of TOTAL protein D signal");
print("     that is inside speckles (e.g. 0.30 = 30% of all signal).");
print("     USE: If speckles are 10% of area but hold 30% of signal,");
print("     protein is strongly concentrated. If treatment shifts this");
print("     from 30% to 15%, protein is redistributing outward.");
print("     Compare with Speckle_Area_Fraction: if Signal_Fraction >>>");
print("     Area_Fraction, protein is enriched. If they converge,");
print("     distribution is becoming uniform.");
print("   - Signal_Fraction_NonSpeckle : 1 - Signal_Fraction_Speckle");
print("   --- Protein D three-tier metrics (fold-over-mean) ---");
print("   - Tier_High_Threshold / Tier_Mid_Threshold : raw intensity cutoffs");
print("   - Area_Fraction_High / Mid / Low / HighMid : fraction of nucleus in each tier");
print("     USE: If High area grows with treatment, condensates are expanding.");
print("     If it shrinks, they are dissolving. Area is FREE to change.");
print("   - Mean_ProtD_High / Mid / Low / HighMid : average intensity per tier");
print("   - Signal_Fraction_High / Mid / Low / HighMid : fraction of total signal per tier");
print("   - Ratio_High_Low : condensate vs diffuse intensity ratio");
print("     USE: Higher = stronger partitioning. Dropping = homogenizing.");
print("   - Ratio_High_Mid : core vs network intensity ratio");
print("   - Ratio_HighMid_Low : all concentrated signal vs diffuse");
print("   - High_vs_Speckle_Overlap : fraction of High tier inside speckles");
print("   - Mid_vs_Speckle_Overlap : fraction of Mid tier inside speckles");
print("   - HighMid_vs_Speckle_Overlap : fraction of High+Mid inside speckles");
print("");
print("2. ProteinD_RadialProfile.csv");
print("   One row per nucleus per distance bin. Columns:");
print("   - Distance_um : distance from nearest speckle edge in µm");
print("     (0 = inside speckle, ~0.16 µm = first ring outside, etc.)");
print("   - Mean_ProtD_raw : average intensity at this distance");
print("   - Mean_ProtD_normalized : fold over nuclear mean (1.0 = average)");
print("     USE: Plot normalized values vs distance. The SHAPE of this");
print("     curve shows the peri-speckle network. Slow decay = network");
print("     extending outward. Sharp drop = protein confined to speckles.");
print("     Flat = uniformly distributed.");
print("   - N_pixels : how many pixels in this ring (confidence check)");
print("");
print("3. ProteinD_Histogram.csv");
print("   One row per nucleus per intensity bin. Columns:");
print("   - Bin_center_raw : intensity value (16-bit units)");
print("   - Bin_center_normalized : fold over nuclear mean");
print("   - Pixel_count : pixels in this bin");
print("   - Fraction_of_nucleus : what % of nucleus has this intensity");
print("   - CDF : cumulative fraction at or below this intensity");
print("     USE: Plot CDF with normalized x-axis. Shift right =");
print("     more bright pixels (more accumulation). Compare across");
print("     nuclei and conditions on the SAME x-axis.");
print("");
print("4. CHECK images (PNG):");
print("   - CHECK_01_Nuclear_Outlines_on_DAPI.png");
print("   - CHECK_02_Speckle_Outlines_on_FITC.png");
print("   - CHECK_03_Outlines_on_ProteinD.png");
print("   - CHECK_04_DistMap_NucN.png (one per nucleus)");
print("   - CHECK_05a_ProtD_HighTier_NucN.png (high tier only, one per nucleus)");
print("   - CHECK_05b_High_vs_Speckles_NucN.png (high tier + speckles, one per nucleus)");
print("   - CHECK_05c_ProtD_HighMid_NucN.png (high + mid tiers, one per nucleus)");
print("   - CHECK_05d_AllTiers_vs_Speckles_NucN.png (all tiers + speckles, one per nucleus)");
print("");
print("5. Nuclear_ROIs.zip");
print("   Reload in ROI Manager to reproduce analysis.");
print("");
print("6. Analysis_Parameters.txt");
print("   Complete record of every parameter used for this run,");
print("   including date/time, image name, Z-slices, threshold");
print("   methods, blur sigmas, rolling ball radius, etc.");
print("   Keep this alongside your data for reproducibility.");
print("");
print("========================================");

// Final dialog
waitForUser("ANALYSIS COMPLETE",
    "All files saved to:\n" + outputDir + "\n\n"
    + "CHECK images let you verify segmentation.\n"
    + "CSV files contain all measurements.\n"
    + "Analysis_Parameters.txt records every setting used.\n\n"
    + "See the FIJI Log window for a full explanation\n"
    + "of what each output column means.\n\n"
    + "Next: use a plotting script (Python/R) to\n"
    + "overlay CDFs and radial profiles across conditions.");
