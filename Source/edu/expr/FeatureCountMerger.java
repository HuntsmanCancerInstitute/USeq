package edu.expr;

import java.io.*;
import java.util.regex.*;

import edu.utah.hci.misc.Gzipper;
import edu.utah.hci.misc.Util;

import java.util.*;
import util.gen.IO;
import util.gen.Misc;
import util.gen.Num;

public class FeatureCountMerger {

	private File[] countFiles;
	private File mergedCountFile;
	private HashMap<String, String>[] geneCounts = null;
	private int numCountFiles;
	private String[] sampleNames;

	public FeatureCountMerger (String[] args){
		processArgs(args);

		try {
			loadCounts();

			writeMergedCounts();

			Util.pl("\nComplete!\n");
			
		} catch (Exception e) {
			e.printStackTrace();
			Util.printErrAndExit("\nERROR merging count files.");
		}
	}


	private void writeMergedCounts() throws FileNotFoundException, IOException {
		Util.pl("\nMerging counts...");
		
		//create hash for all
		TreeSet<String> geneIds = new TreeSet<String>();
		for (int i=0; i< numCountFiles; i++) geneIds.addAll(geneCounts[i].keySet());
		
		Gzipper out = new Gzipper(mergedCountFile);
		
		//add header
		StringBuilder sb = new StringBuilder("geneid");
		for (int i=0; i< sampleNames.length; i++) {
			sb.append("\t");
			sb.append(sampleNames[i]);
		}
		out.println(sb.toString());
		
		//for each geneId
		Iterator<String> it = geneIds.iterator();
		while (it.hasNext()) {
			String geneId = it.next();
			StringBuilder l = new StringBuilder(geneId);
			//for each sample
			for (int i=0; i< numCountFiles; i++) {
				l.append("\t");
				String count = geneCounts[i].get(geneId);
				if (count == null) count = "0";
				l.append(count);
			}
			out.println(l.toString());
		}
		out.close();
	}


	private void loadCounts() throws IOException {
		numCountFiles = countFiles.length;
		
		geneCounts = new HashMap[numCountFiles];
		sampleNames = new String[numCountFiles];
		for (int i=0; i< numCountFiles; i++) geneCounts[i] = new HashMap<String,String>(10000);
		
		Util.pl("Loading counts (fileName parsedId numberGenes)...");
		for (int i=0; i< numCountFiles; i++) {
			Util.p("\t"+countFiles[i].getName()+"\t");
			sampleNames[i] = Misc.removeExtension(countFiles[i].getName());
			
			String[] split = Misc.UNDERSCORE.split(sampleNames[i]);
			if (split.length ==2) sampleNames[i] = split[0];
			Util.p(sampleNames[i]+"\t");

			ArrayList<String> errors = new ArrayList<String>();
			
			BufferedReader in = IO.fetchBufferedReader(countFiles[i]);
			String line;
			String[] tokens;
			while ((line = in.readLine())!=null) {
				line = line.trim();
				if (line.startsWith("#") || line.startsWith("Geneid") || line.length()==0) continue;
				tokens = Misc.TAB.split(line);
				String geneId = tokens[0];
				String counts = tokens[tokens.length-1];
				if(geneCounts[i].containsKey(geneId)) errors.add("Skipping, duplicate geneId -> "+line);
				else geneCounts[i].put(geneId, counts);
			}
			in.close();
			Util.pl(geneCounts[i].size());
			if (errors.size()!=0) {
				for (String e: errors) Util.pl("\t\t"+e);
			}
		}
	}


	/**This method will process each argument and assign new varibles*/
	public void processArgs(String[] args){
		Pattern pat = Pattern.compile("-[a-z]");
		Util.pl("\n"+IO.fetchUSeqVersion()+" Arguments: "+Misc.stringArrayToString(args, " ")+"\n");
		File scanDir = null;
		for (int i = 0; i<args.length; i++){
			String lcArg = args[i].toLowerCase();
			Matcher mat = pat.matcher(lcArg);
			if (mat.matches()){
				char test = args[i].charAt(1);
				try{
					switch (test){
					case 'd': scanDir = new File(args[++i]); break;
					case 'm': mergedCountFile = new File(args[++i]); break;
					case 'h': printDocs(); System.exit(0);
					default: Misc.printExit("\nError: unknown option! " + mat.group());
					}
				}
				catch (Exception e){
					IO.el("\nSorry, something doesn't look right with this parameter: -"+test+"\n");
					e.printStackTrace();
					System.exit(1);
				}
			}
		}
		if (scanDir == null || scanDir.isDirectory() == false || scanDir.exists() == false ) Misc.printErrAndExit("\nERROR: Cannot read the directory you wish to scan for featureCount files? "+scanDir);
		
		File[][] tot = new File[3][];
		tot[0] = IO.fetchFilesRecursively(scanDir, ".counts");
		tot[1] = IO.fetchFilesRecursively(scanDir,".counts.gz");
		tot[2] = IO.fetchFilesRecursively(scanDir,".counts.zip");
		countFiles = IO.collapseFileArray(tot);
		Arrays.sort(countFiles);
		if (countFiles == null || countFiles.length ==0 || countFiles[0].canRead() == false) Misc.printExit("\nERROR: cannot find any xxx.count(.zip/.gz OK) files?");

		if (mergedCountFile == null) {
			mergedCountFile = new File(scanDir, "mergedFeatureCounts.txt.gz");
		}
		else if (mergedCountFile.getName().endsWith(".gz")==false) {
			mergedCountFile = new File(mergedCountFile.toString()+".gz");
		}
	}	

	public static void printDocs(){ 
		System.out.println("\n" +
				"**************************************************************************************\n" +
				"**                           Feature Count Merger: Oct 2026                         **\n" +
				"**************************************************************************************\n" +
				"Merges the xxx.count files generated by Subread's featureCount transcript abundance\n"+
				"counter. See https://subread.sourceforge.net   Only the Geneid and final count value\n"+
				"are saved.\n\n"+

				"-d Path to a root directory containing sub folders with individual sample xxx.counts\n"+
				"      (.gz/.zip OK) files. Recursive.\n"+
				"-m (Optional) path to save the merged count file, must end in .gz\n"+ 

				"\nExample: java -jar -Xmx1G pathTo/USeq/Apps/FeatureCountMerger -d Jobs/ -m \n"+
				"              mergedCounts.tsv.gz \n\n" +

				"**************************************************************************************\n");		
	}

	public static void main(String[] args) {
		if (args.length == 0) {
			printDocs();
			System.exit(0);
		}
		else new FeatureCountMerger(args);
	}
}
