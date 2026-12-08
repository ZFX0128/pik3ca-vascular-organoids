//@ File(label="Input folder (single-image TIFF, PNG, JPEG, BMP)", style="directory") inputDir
//@ File(label="Output parent folder", style="directory") outputDir
import ij.IJ
import java.nio.file.Files
import java.util.jar.JarFile
import groovy.io.FileType

// Resolve classes from the installed AngioTool2 JAR, including its package prefix.
def loader = IJ.getClassLoader()
def jarRoot = new File(IJ.getDirectory("imagej"), "plugins")
def jars = []
jarRoot.eachFileRecurse(FileType.FILES) { f ->
    if (f.name.toLowerCase().contains("angio") && f.name.endsWith(".jar")) jars << f
}
def names = []
jars.each { f ->
    new JarFile(f).withCloseable { jar -> jar.entries().each { e ->
        if (e.name.endsWith(".class")) names << e.name.replace('/', '.').replaceFirst(/\.class$/, '')
    }}
}
def lookup = { suffix ->
    def matches = names.unique().findAll { it.endsWith("." + suffix) }
    if (matches.size() != 1) throw new IllegalStateException("Cannot resolve " + suffix + " in installed AngioTool2.jar: " + matches)
    loader.loadClass(matches[0])
}
def analyzer = lookup("Analyzer")
def parameters = lookup("AnalyzerParameters").defaults()
def batch = lookup("BatchProcessing")
def imageIO = lookup("ImageFile")
def runner = lookup('ISliceRunner$Series').getDeclaredConstructor().newInstance()
def dataClass = lookup('Analyzer$Data')
parameters.with {
    sigmas = [4d] as double[]
    thresholdLow = 8
    thresholdHigh = 255
    shouldRemoveSmallParticles = true
    removeSmallParticlesThreshold = 10
    shouldFillBrightShapes = true
    brightShapeThresholdFactor = 1.5
    shouldApplyMinBoxness = true
    minBoxness = 0.08
    shouldApplyMinAreaLength = true
    minAreaLengthRatio = 16
    shouldFillHoles = false
    shouldUseFastSkeletonizer = false
    shouldCapSkelIterations = true
    maxSkelIterations = 25
    shouldComputeThickness = true
    shouldComputeLacunarity = true
    shouldResizeImage = false
    shouldApplyLinearScale = false
    shouldRemapColors = false
    shouldIsolateBrightestChannelInOutput = true
    shouldExpandOutputToGrayScale = true
    shouldDrawOutline = shouldDrawSkeleton = shouldDrawBranchPoints = shouldDrawConvexHull = true
    outlineSize = 1
    skeletonSize = 2
    branchingPointsSize = 4
    convexHullSize = 1
}
def root = inputDir.canonicalFile.toPath()
def inputs = []
inputDir.eachFileRecurse(FileType.FILES) { f ->
    def rel = root.relativize(f.canonicalFile.toPath())
    if (!rel.any { it.toString().startsWith("AngioTool_run_") } &&
        f.name ==~ /(?i).+\.(tiff?|png|jpe?g|bmp)/) inputs << f
}
inputs.sort { it.absolutePath }
if (!inputs) throw new IllegalArgumentException("No supported images in input folder.")
def out = Files.createTempDirectory(outputDir.toPath(), "AngioTool_run_").toFile()
def data = dataClass.getDeclaredConstructor(int[].class, Integer.TYPE).newInstance(parameters.brightnessLineSegments, 2)
def book = batch.createBatchWriterWithNewSheet(new ArrayList(), out, "result_stats.xlsx", parameters)
def widths = new File(out, "effective_width_px.csv")
widths.text = "image,vessel_area_px2,total_length_px,effective_width_px\n"
int ok = 0
try {
    inputs.eachWithIndex { f, i ->
        IJ.showProgress(i, inputs.size())
        def buffer = null
        try {
            buffer = imageIO.acquireImageForAnalysis(f.absolutePath, 1.0d)
            if (buffer == null) throw new IOException("Could not decode image")
            def stats = analyzer.analyze(data, f, buffer, parameters, runner)
            analyzer.drawOverlay(parameters, data.convexHull, data.skelResult, data.analysisImage.buf,
                buffer.pixels, buffer.pixels, null, buffer.width, buffer.height, buffer.brightestChannel)
            def rel = root.relativize(f.canonicalFile.toPath()).toString()
            def target = new File(new File(out, "result_images"), rel + ".png")
            Files.createDirectories(target.parentFile.toPath())
            imageIO.saveImage(buffer, "png", target.absolutePath)
            if (!target.isFile() || target.length() == 0) throw new IOException("Empty PNG output")
            batch.writeBatchResultToSheet(book, stats)
            def width = stats.totalLength > 0 ? stats.vesselMMArea / stats.totalLength : ""
            widths.append('"' + rel.replace('"', '""') + '",' + stats.vesselMMArea + ',' + stats.totalLength + ',' + width + '\n', 'UTF-8')
            ok++
        } catch (Exception ex) {
            new File(out, "failed_images.txt").append(f.absolutePath + "\t" + ex.toString() + "\n", "UTF-8")
            IJ.log("Failed: " + f.name + " — " + ex)
        } finally {
            if (buffer != null) imageIO.releaseImage(buffer)
        }
    }
    book.save()
} finally {
    data.nullify()
    IJ.showProgress(1.0d)
}
IJ.showMessage("AngioTool batch", "Completed " + ok + " / " + inputs.size() + " images.\n" + out.absolutePath)
