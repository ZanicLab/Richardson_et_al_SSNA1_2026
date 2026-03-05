macro "Export_LineProfiles_3ch_to_CSV" {

    if (roiManager("count") == 0)
        exit("ROI Manager is empty.");

    outDir = getDirectory("Choose output folder");
    print("Chosen outDir = [" + outDir + "]");

    if (outDir == "" || outDir == "null")
        exit("No output folder chosen. Fiji returned: [" + outDir + "]");

    if (!endsWith(outDir, File.separator))
        outDir = outDir + File.separator;

    getPixelSize(unit, pw, ph, pd);
    if (pw == 0)
        exit("Pixel width is 0 — set calibration first.");

    nRois = roiManager("count");

    for (i = 0; i < nRois; i++) {
        roiManager("Select", i);

        // Get profiles for each channel as separate arrays
        Stack.setChannel(1); p1 = getProfile();
        Stack.setChannel(2); p2 = getProfile();
        Stack.setChannel(3); p3 = getProfile();

        profLen = lengthOf(p1);

        // Safety: ensure same length
        if (lengthOf(p2) != profLen || lengthOf(p3) != profLen)
            exit("Profile lengths differ across channels for ROI " + (i+1));

        roiIndexStr = d2s(i+1, 0);
        while (lengthOf(roiIndexStr) < 4) roiIndexStr = "0" + roiIndexStr;

        outPath = outDir + "ROI_" + roiIndexStr + ".csv";
        File.saveString("dist_um,ch1,ch2,ch3\n", outPath);

        for (k = 0; k < profLen; k++) {
            dist_um = k * pw;
            line = "" + dist_um + "," + p1[k] + "," + p2[k] + "," + p3[k] + "\n";
            File.append(line, outPath);
        }
    }

    showMessage("Done", "Exported " + nRois + " ROI profiles to:\n" + outDir);
}