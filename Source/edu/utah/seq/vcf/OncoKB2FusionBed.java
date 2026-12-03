package edu.utah.seq.vcf;
import java.io.*;
import java.util.*;
import java.util.regex.*;
import util.gen.*;

/**Takes an OncoKB annotated gene fusion file output and appends the OncoKB column values to the original parsed bed
 * from the StarFusion2Bed app
 * @author Nix
 * */
public class OncoKB2FusionBed {

	//user fields
	private File bedFile = null;
	private File okbAnnoFile = null;
	private File joinedResultsBedFile = null;

	//internal
	private HashMap<String, String> nameInfo = new HashMap<String, String>();

	//constructor
	public OncoKB2FusionBed(String[] args){
		//start clock
		long startTime = System.currentTimeMillis();

		//process args
		processArgs(args);

		loadFusionResults();

		loadAndJoinResults();

		//finish and calc run time
		double diffTime = ((double)(System.currentTimeMillis() -startTime))/1000;
		System.out.println("\nDone! "+Math.round(diffTime)+" seconds\n");
	}

	private void loadFusionResults() {
		IO.pl("Loading OncoKB fusion results...");
		BufferedReader in = null;

		try {
			String line = null;
			String[] f = null;
			boolean headerOK = false;
			in = IO.fetchBufferedReader(okbAnnoFile);

			while ((line = in.readLine()) != null) {
				line = line.trim();
				if (line.startsWith("#") || line.length()==0) continue;
				//		0					1		2			3					4					5					6	7	8	9	10	11	12	13	14	15	16	17	18	19	20	21	22	23	24	25	26	27	28						
				//Tumor_Sample_Barcode	Fusion	ANNOTATED	GENE_IN_ONCOKB	VARIANT_IN_ONCOKB	MUTATION_EFFECT	MUTATION_EFFECT_CITATIONS	ONCOGENIC	LEVEL_1	LEVEL_2	LEVEL_3A	LEVEL_3B	LEVEL_4	LEVEL_R1	LEVEL_R2	HIGHEST_LEVEL	HIGHEST_SENSITIVE_LEVEL	HIGHEST_RESISTANCE_LEVEL	TX_CITATIONS	LEVEL_Dx1	LEVEL_Dx2	LEVEL_Dx3	HIGHEST_DX_LEVEL	DX_CITATIONS	LEVEL_Px1	LEVEL_Px2	LEVEL_Px3	HIGHEST_PX_LEVEL	PX_CITATIONS						
				f = Misc.TAB.split(line);
				//Header line?
				if (line.startsWith("Tumor_Sample_Barcode")) {
					//Fusion?
					if (f[1].equals("Fusion")==false) break;
					//MUTATION_EFFECT
					if (f[5].equals("MUTATION_EFFECT")==false) break;
					//ONCOGENIC
					if (f[7].equals("ONCOGENIC")==false) break;
					//HIGHEST_LEVEL
					if (f[15].equals("HIGHEST_LEVEL")==false) break;
					headerOK = true;
				}
				else {
					if (headerOK == false) throw new Exception("Failed to load the header from the OncoKB results file.");
					String fusionNameWithTwoDashes = f[0];
					String mutationEffect = f[5].replace(" ", "_");
					String oncoCategory = f[7].replace(" ", "_");
					String level = ".";
					if (f.length > 15) {
						level = f[15].replace(" ", "_");
						if (level.length()==0) level = ".";
					}


					nameInfo.put(fusionNameWithTwoDashes, ";"+oncoCategory+";"+mutationEffect+";"+level);
				}
			}
		} catch (Exception e) {
			e.printStackTrace();
			Misc.printErrAndExit("\nProblem loading OncoKB fusion results file "+okbAnnoFile);
		} finally {
			IO.closeNoException(in);
		}


	}


	private void loadAndJoinResults() {
		IO.pl("Writing out joined fusion results with OncoKB annotations...");
		Gzipper out = null;
		BufferedReader in = null;

		try {
			out = new Gzipper(joinedResultsBedFile);
			in = IO.fetchBufferedReader(bedFile);
			String line = null;
			String[] f = null;

			while ((line = in.readLine()) != null) {
				line = line.trim();
				if (line.length()==0) continue;
				if (line.startsWith("#")) {
					if (line.startsWith("#Chr")) out.println(line);
					else if (line.startsWith("##Info:")) {
						//oncoCategory+";"+mutationEffect+";"+level
						out.println(line+"; OncoKB Catagory; Mutation Effect; Highest Level");
					}
				}
				else {
					f= Misc.TAB.split(line);
					String[] splitInfo = Misc.SEMI_COLON.split(f[3]);
					String anno = nameInfo.get(splitInfo[0]);
					if (anno == null) throw new Exception("Failed to find OncoKB annotations for "+anno+" in "+line);
					f[3]= f[3]+anno;
					out.println(Misc.stringArrayToString(f, "\t"));
				}
			}

		} catch (Exception e) {
			joinedResultsBedFile.deleteOnExit();
			e.printStackTrace();
			Misc.printErrAndExit("\nProblem writing out joined results to "+ joinedResultsBedFile);
		} finally {
			out.closeNoException();
			IO.closeNoException(in);
		}


	}



	public static void main(String[] args) {
		if (args.length ==0){
			printDocs();
			System.exit(0);
		}
		new OncoKB2FusionBed(args);
	}		


	/**This method will process each argument and assign new variables*/
	public void processArgs(String[] args){
		Pattern pat = Pattern.compile("-[a-z]");
		System.out.println("\n"+IO.fetchUSeqVersion()+" Arguments: "+Misc.stringArrayToString(args, " ")+"\n");
		for (int i = 0; i<args.length; i++){
			String lcArg = args[i].toLowerCase();
			Matcher mat = pat.matcher(lcArg);
			if (mat.matches()){
				char test = args[i].charAt(1);
				try{
					switch (test){
					case 'b': bedFile = new File(args[++i]); break;
					case 'm': joinedResultsBedFile = new File(args[++i]); break;
					case 'o': okbAnnoFile = new File(args[++i]); break;
					case 'h': printDocs(); System.exit(0);
					default: Misc.printErrAndExit("\nProblem, unknown option! " + mat.group());
					}
				}
				catch (Exception e){
					Misc.printErrAndExit("\nSorry, something doesn't look right with this parameter: -"+test+"\n");
				}
			}
		}
	}	

	public static void printDocs(){
		System.out.println("\n" +
				"**************************************************************************************\n" +
				"**                            OncoKB 2 Fusion Bed : Oct 2026                        **\n" +
				"**************************************************************************************\n" +
				"Parses and combines the annotations for OncoKB for fusion gene results from the STAR\n"+
				"Fusion workflow.  See the USeq StarFusion2Bed app.\n"+

				"\nRequired Params:\n"+
				"-o Path to the output of the OncoKB FusionAnnotator.py script\n"+
				"-b Path to the bed file output from the USeq StarFusion2Bed tool\n"+
				"-m Path to write the combine bed file, must end in xxx.bed.gz\n"+


				"\nExample: java -jar pathTo/USeq/Apps/OncoKB2FusionBed -o oncoKBFusionAnnotations.txt\n"+
				"              -b simpleStarFusion2Bed.tmp.bed.gz -m annotatedStarFusion.bed.gz\n"+

				"\n**************************************************************************************\n");

	}
}
