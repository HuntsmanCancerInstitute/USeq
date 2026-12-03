package edu.utah.seq.vcf.json.tempusv3;

import java.io.*;
import java.util.regex.*;
import org.json.*;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import htsjdk.samtools.reference.ReferenceSequence;
import util.bio.annotation.Bed;
import util.gen.*;
import java.util.*;

/**
 * Takes one or more patient json v3.3+ v4+ reports from Tempus tests and converts the variants into vcf format. This is a mix of somatic, inherited, snv/indel, and cnvs.
 * @author david.nix@hci.utah.edu 
 **/
public class TempusV3JsonSpecimenExporter {

	//user defined fields
	private File[] jsonFiles = null;
	
	
	//constructors
	public TempusV3JsonSpecimenExporter(String[] args){
		try {
			long startTime = System.currentTimeMillis();
			processArgs(args);

			for (File f: jsonFiles) {
				TempusV3JsonSummary s = TempusV3Json2Vcf.parseJsonNoVariants(f);
				for (TempusV3Specimen specimen: s.getTempusSpecimens()) {
					String diagnosis = specimen.getOriginPathLabDiagnosis();
					if (diagnosis != null && diagnosis.length()!=0) {
						IO.pl(f.getName()+"\t"+specimen.fetchPathLabInfo());
					}
				}
			}
			

			//finish and calc run time
			double diffTime = ((double)(System.currentTimeMillis() -startTime))/60000;
			System.out.println("\nDone! "+Math.round(diffTime)+" Min\n");

		} catch (Exception e) {
			e.printStackTrace();
			Misc.printErrAndExit("\nProblem running TempusV3Json2Vcf app!");
		}
	}
	

	public static void main(String[] args) {
		if (args.length ==0){
			printDocs();
			System.exit(0);
		}
		new TempusV3JsonSpecimenExporter(args);
	}		

	/**This method will process each argument and assign new varibles
	 * @throws IOException */
	public void processArgs(String[] args) throws IOException{
		Pattern pat = Pattern.compile("-[a-z]");
		String useqVersion = IO.fetchUSeqVersion();
		String source = useqVersion+" Args: USeq/TempusV3JsonSpecimenExporter "+ Misc.stringArrayToString(args, " ");
		System.out.println("\n"+ source +"\n");
		File forExtraction = null;
		for (int i = 0; i<args.length; i++){
			String lcArg = args[i].toLowerCase();
			Matcher mat = pat.matcher(lcArg);
			if (mat.matches()){
				char test = args[i].charAt(1);
				try{
					switch (test){
					case 'j': forExtraction = new File(args[++i]); break;
					default: Misc.printErrAndExit("\nProblem, unknown option! " + mat.group());
					}
				}
				catch (Exception e){
					Misc.printErrAndExit("\nSorry, something doesn't look right with this parameter: -"+test+"\n");
				}
			}
		}
		
		//pull json files
		if (forExtraction == null || forExtraction.exists() == false) Misc.printErrAndExit("\nError: please enter a path to a Tempus json file or directory containing such.\n");
		File[][] tot = new File[3][];
		tot[0] = IO.extractFiles(forExtraction, ".json");
		tot[1] = IO.extractFiles(forExtraction,".json.gz");
		tot[2] = IO.extractFiles(forExtraction,".json.zip");
		jsonFiles = IO.collapseFileArray(tot);
		if (jsonFiles == null || jsonFiles.length ==0 || jsonFiles[0].canRead() == false) Misc.printExit("\nError: cannot find your xxx.json(.zip/.gz OK) file(s)!\n");

		
	}	

	public static void printDocs(){
		System.out.println("\n" +
				"**************************************************************************************\n" +
				"**                        Tempus V3 Json Specimen Exporter: Nov 2026                **\n" +
				"**************************************************************************************\n" +
				"Exports specimine information for pathology laboratory retrieval. Must be v3+\n"+

				"\nOptions:\n"+
				"-j Path to a directory containing json report files downloaded from Tempus.\n"+
				
				"\nExample: java -Xmx2G -jar pathToUSeq/Apps/TempusV3JsonSpecimenExporter -j Jsons/\n\n" +

				"**************************************************************************************\n");

	}

	
}
