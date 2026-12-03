package edu.utah.seq.run.caris;

public class CarisSpecimen {
	
	//fields
	private String specimenId = null;
	private String specimenAccessionId = null;
	private String specimenSite = null;
	private String specimenCollectionDate = null;
	
	//
	public String toString() {
		StringBuilder sb = new StringBuilder();
		sb.append("specimenId\t"+ specimenId);
		sb.append("\nspecimenAccessionId\t"+ specimenAccessionId);
		sb.append("\nspecimenSite\t"+ specimenSite);
		sb.append("\nspecimenCollectionDate\t"+ specimenCollectionDate);
		return sb.toString();
	}
	
	public void addPathLabRequestInfo(StringBuilder sb) {
		sb.append(specimenId); sb.append("\t");
		sb.append(specimenSite);sb.append("\t");
		sb.append(specimenCollectionDate);
	}
	
	//setters and getters
	public String getSpecimenId() {
		return specimenId;
	}
	public void setSpecimenId(String specimenId) {
		this.specimenId = specimenId;
	}
	public String getSpecimenAccessionId() {
		return specimenAccessionId;
	}
	public void setSpecimenAccessionId(String specimenAccessionId) {
		this.specimenAccessionId = specimenAccessionId;
	}
	public String getSpecimenSite() {
		return specimenSite;
	}
	public void setSpecimenSite(String specimenSite) {
		this.specimenSite = specimenSite;
	}
	public String getSpecimenCollectionDate() {
		return specimenCollectionDate;
	}
	public void setSpecimenCollectionDate(String specimenCollectionDate) {
		this.specimenCollectionDate = specimenCollectionDate;
	}
}
