// Fiji / ImageJ macro: single-plane CD31 TIFF preprocessing, v1.0
// RGB or grayscale -> 8-bit -> Enhance Contrast, saturated=0.1%, Normalize.
// Equalize histogram OFF. Process full image. Preserve image dimensions.
// Includes all subfolders and preserves their relative paths.
// Choose an input tree containing ONLY the unprocessed TIFFs intended for this run.
// RGB conversion uses the CURRENT Fiji conversion setting, as in manual Image > Type > 8-bit.
// Keep Edit > Options > Conversions unchanged from the representative images you checked.
// 16/32-bit inputs, if present, are scaled from their actual min/max before 8-bit conversion.
// Multi-plane/multi-channel/time-series images are skipped and recorded.
// Inputs and existing output images are never overwritten.

var inputRoot, outputRoot, logPath, processed = 0, skipped = 0;

requires("1.53");
inputRoot = getDirectory("1. Choose UNPROCESSED TIFF folder (including subfolders)");
outputRoot = getDirectory("2. Choose a SEPARATE output folder");

// Normalize separators and case for the Windows path comparison.
inCheck = replace(inputRoot, "\\", "/");
outCheck = replace(outputRoot, "\\", "/");
if (startsWith(getInfo("os.name"), "Windows")) {
    inCheck = toLowerCase(inCheck);
    outCheck = toLowerCase(outCheck);
}
if (startsWith(outCheck, inCheck) || startsWith(inCheck, outCheck))
    exit("Choose separate input and output folders. Neither may contain the other.");

logPath = outputRoot + "preprocess_log_" + d2s(getTime(), 0) + ".csv";
File.saveString("input_relative_path,output_relative_path,input_bit_depth,width,height,status\n", logPath);
saveSettings();
setBatchMode(true);
processFolder("");
setBatchMode(false);
restoreSettings();
print("TWS preprocessing: " + processed + " saved; " + skipped + " skipped.");
print("Output: " + outputRoot);
print("Log: " + logPath);
showMessage("Finished", "Saved: " + processed + "\nSkipped: " + skipped
    + "\n\nOutput:\n" + outputRoot + "\n\nSkipped files are listed in the CSV log.");

function processFolder(relativeFolder) {
    names = getFileList(inputRoot + relativeFolder);
    Array.sort(names);
    for (j = 0; j < names.length; j++) {
        name = names[j];
        inputPath = inputRoot + relativeFolder + name;
        if (File.isDirectory(inputPath)) {
            processFolder(relativeFolder + name);
        } else {
            lower = toLowerCase(name);
            if (endsWith(lower, ".tif") || endsWith(lower, ".tiff"))
                processImage(relativeFolder, name);
        }
    }
}

function processImage(relativeFolder, name) {
    relativeInput = relativeFolder + name;
    stem = substring(name, 0, lastIndexOf(name, "."));
    relativeOutput = relativeFolder + stem + "_8bit_norm01.tif";
    destination = outputRoot + relativeOutput;

    if (File.exists(destination)) {
        skipped++;
        File.append(csv(relativeInput) + "," + csv(relativeOutput)
            + ",,,,SKIP_output_exists\n", logPath);
        return;
    }

    open(inputRoot + relativeInput);
    getDimensions(w, h, c, z, t);
    originalDepth = bitDepth;
    if (c != 1 || z != 1 || t != 1) {
        skipped++;
        File.append(csv(relativeInput) + ",," + originalDepth + "," + w + "," + h
            + ",SKIP_not_single_plane_single_channel\n", logPath);
        close();
        return;
    }

    run("Select None");
    if (originalDepth == 16 || originalDepth == 32) {
        resetMinAndMax();
        setOption("ScaleConversions", true);
        setOption("CalibrateConversions", false);
    }
    run("8-bit");
    run("Grays");
    run("Enhance Contrast...", "saturated=0.1 normalize");
    setMinAndMax(0, 255);

    File.makeDirectory(outputRoot + relativeFolder);
    saveAs("Tiff", destination);
    close();
    processed++;
    File.append(csv(relativeInput) + "," + csv(relativeOutput) + ","
        + originalDepth + "," + w + "," + h + ",OK\n", logPath);
    showStatus("Saved " + processed + ": " + relativeInput);
}

function csv(value) {
    return "\"" + replace(value, "\"", "\"\"") + "\"";
}
