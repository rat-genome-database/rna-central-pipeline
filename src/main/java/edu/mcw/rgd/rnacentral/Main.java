package edu.mcw.rgd.rnacentral;

import edu.mcw.rgd.datamodel.Gene;
import edu.mcw.rgd.datamodel.SpeciesType;
import edu.mcw.rgd.datamodel.Transcript;
import edu.mcw.rgd.datamodel.XdbId;
import edu.mcw.rgd.process.CounterPool;
import edu.mcw.rgd.process.FileDownloader2;
import edu.mcw.rgd.process.MemoryMonitor;
import edu.mcw.rgd.process.Utils;
import org.apache.commons.collections4.CollectionUtils;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.springframework.beans.factory.support.DefaultListableBeanFactory;
import org.springframework.beans.factory.xml.XmlBeanDefinitionReader;
import org.springframework.core.io.FileSystemResource;

import java.io.BufferedReader;
import java.text.SimpleDateFormat;
import java.util.*;

/**
 * @author mtutaj
 * @since 3/01/19
 */
public class Main {

    private static final String ALL_SPECIES = "All species"; // id-count summary: totals across species

    private final DAO dao = new DAO();
    private String version;
    private String pipelineName;
    private int xdbKeyForRNACentral;
    private String refSeqMappingFile;
    private String rgdMappingFile;
    private String ensemblMappingFile;

    Logger log = LogManager.getLogger("status");
    Logger logMultimatch = LogManager.getLogger("multimatch");
    // species are processed in parallel, and the same conflict could be encountered multiple times
    private final Set<String> multimatchesLogged = Collections.synchronizedSet(new HashSet<>());

    public static void main(String[] args) throws Exception {

        DefaultListableBeanFactory bf = new DefaultListableBeanFactory();
        new XmlBeanDefinitionReader(bf).loadBeanDefinitions(new FileSystemResource("properties/AppConfigure.xml"));
        Main manager = (Main) (bf.getBean("manager"));

        try {
            manager.run();
        }catch (Exception e) {
            Utils.printStackTrace(e, manager.log);
            throw e;
        }
    }

    public void run() throws Exception {

        long startTime = System.currentTimeMillis();

        String msg = getVersion();
        log.info(msg);

        msg = dao.getConnectionInfo();
        log.info("   "+msg);

        SimpleDateFormat sdt = new SimpleDateFormat("yyyy-MM-dd HH:mm:ss");
        log.info("   started at "+sdt.format(new Date(startTime)));

        MemoryMonitor memoryMonitor = new MemoryMonitor();
        memoryMonitor.start();

        boolean ok = false;
        try {
            String refSeqFile = downloadFile( getRefSeqMappingFile(), "data/refseq_mapping" );
            String ensemblFile = downloadFile( getEnsemblMappingFile(), "data/ensembl_mapping" );

            List<Integer> speciesTypeKeys = new ArrayList<>(SpeciesType.getSpeciesTypeKeys());
            speciesTypeKeys.removeIf(speciesTypeKey -> !SpeciesType.isSearchable(speciesTypeKey));

            // process every species in parallel
            // per species: id count, plus inserted and deleted id counts (keys: 'species', 'species|inserted', 'species|deleted')
            CounterPool idCounters = new CounterPool();
            speciesTypeKeys.parallelStream().forEach( speciesTypeKey -> {
                try {
                    run(speciesTypeKey, refSeqFile, ensemblFile, idCounters);
                } catch (Exception e) {
                    throw new RuntimeException(e);
                }
            });

            log.info("");
            log.info("=== RNACentral id count");
            speciesTypeKeys.stream()
                .map(SpeciesType::getCommonName)
                .filter(speciesName -> idCounters.get(speciesName)>0 || idCounters.get(speciesName+"|deleted")>0)
                .sorted(Comparator.comparingInt((String speciesName) -> idCounters.get(speciesName)).reversed())
                .forEach(speciesName -> log.info(formatIdCount(speciesName, idCounters)));
            log.info("--------------------------");
            log.info(formatIdCount(ALL_SPECIES, idCounters));

            ok = true;
        } finally {
            memoryMonitor.stop();
            log.info("");
            log.info(memoryMonitor.getSummary());
            log.info((ok ? "===    time elapsed: " : "=== FAILED, time elapsed: ") + Utils.formatElapsedTime(startTime, System.currentTimeMillis()));
            log.info("");
        }
    }

    /**
     * format summary line for a species, f.e. '         Mouse -   152,285  (inserted 12, deleted 3)';
     * inserted / deleted counts are shown only when nonzero
     */
    String formatIdCount( String speciesName, CounterPool idCounters ) {

        List<String> changes = new ArrayList<>();
        int inserted = idCounters.get(speciesName+"|inserted");
        if( inserted>0 ) {
            changes.add("inserted " + Utils.formatThousands(inserted));
        }
        int deleted = idCounters.get(speciesName+"|deleted");
        if( deleted>0 ) {
            changes.add("deleted " + Utils.formatThousands(deleted));
        }
        String changeInfo = changes.isEmpty() ? "" : "  (" + String.join(", ", changes) + ")";

        return String.format("%14s - %9s", speciesName, Utils.formatThousands(idCounters.get(speciesName))) + changeInfo;
    }

    String downloadFile( String externalFileName, String localFileName ) throws Exception {

        FileDownloader2 fd = new FileDownloader2();
        fd.setExternalFile(externalFileName);
        fd.setLocalFile(localFileName);
        fd.setUseCompression(true);
        fd.setPrependDateStamp(true);
        return fd.downloadNew();
    }

    public void run(int speciesTypeKey, String refSeqFile, String ensemblFile, CounterPool idCounters) throws Exception {

        // get taxon id for given species
        final String taxonId = Integer.toString(SpeciesType.getTaxonomicId(speciesTypeKey));
        CounterPool counters = new CounterPool();

        String species = SpeciesType.getCommonName(speciesTypeKey);
        log.debug("START for "+species);


        Set<XdbId> idsIncoming = new HashSet<>();

        // parse incoming files
        parseRefSeqFile(idsIncoming, refSeqFile, taxonId, species, counters);
        if( speciesTypeKey==SpeciesType.RAT ) {
            parseRgdFile(idsIncoming, taxonId, species, counters);
        }
        parseEnsemblFile(idsIncoming, taxonId, ensemblFile, species, counters);


        // QC
        List<XdbId> idsInRgd = dao.getRNACentralIds(speciesTypeKey, getPipelineName(), getXdbKeyForRNACentral());
        log.debug("QC: get incoming "+getPipelineName()+" Ids for "+species);

        // determine to-be-inserted RNACentral ids
        log.debug("QC: determine to-be-inserted "+getPipelineName()+" Ids for "+species);
        Collection<XdbId> idsToBeInserted = CollectionUtils.subtract(idsIncoming, idsInRgd);

        // determine matching RNACentral ids
        // note: in-rgd objects first, so the matching set carries ACC_XDB_KEY for the modification-date update
        log.debug("QC: determine matching "+getPipelineName()+" Ids for "+species);
        Collection<XdbId> idsMatching = CollectionUtils.intersection(idsInRgd, idsIncoming);

        // determine to-be-deleted RNACentral ids
        log.debug("QC: determine to-be-deleted "+getPipelineName()+" Ids for "+species);
        Collection<XdbId> idsToBeDeleted = CollectionUtils.subtract(idsInRgd, idsIncoming);


        // loading
        if( !idsToBeInserted.isEmpty() ) {
            dao.insertXdbs(idsToBeInserted);
        }

        if( !idsToBeDeleted.isEmpty() ) {
            dao.deleteXdbIds(idsToBeDeleted);
        }

        if( !idsMatching.isEmpty() ) {
            dao.updateModificationDate(idsMatching);
        }


        synchronized(this) {
            log.info("===");
            log.info("summary for "+species);
            log.info(    "   Lines processed   = " + Utils.formatThousands(counters.get("linesProcessedForSpecies")));

            int matchByRefSeq = counters.get("matchByRefSeq");
            if( matchByRefSeq!=0 ) {
                log.info("   RefSeq match      = " + Utils.formatThousands(matchByRefSeq));
            }

            int noMatchByRefSeq = counters.get("noMatchByRefSeq");
            if( noMatchByRefSeq!=0 ) {
                log.info("   RefSeq no match   = " + Utils.formatThousands(noMatchByRefSeq));
            }

            int multimatchByRefSeq = counters.get("multimatchByRefSeq");
            if( multimatchByRefSeq!=0 ) {
                log.info("   RefSeq multimatch = " + Utils.formatThousands(multimatchByRefSeq));
            }


            int matchByRgdId = counters.get("matchByRgdId");
            if( matchByRgdId!=0 ) {
                log.info("   RGD match         = " + Utils.formatThousands(matchByRgdId));
            }

            int noMatchByRgdId = counters.get("noMatchByRgdId");
            if( noMatchByRgdId!=0 ) {
                log.info("   RGD no match      = " + Utils.formatThousands(noMatchByRgdId));
            }


            int matchByEnsembl = counters.get("matchByEnsembl");
            if( matchByEnsembl!=0 ) {
                log.info("   Ensembl match      = " + Utils.formatThousands(matchByEnsembl));
            }

            int noMatchByEnsembl = counters.get("noMatchByEnsembl");
            if( noMatchByEnsembl!=0 ) {
                log.info("   Ensembl no match   = " + Utils.formatThousands(noMatchByEnsembl));
            }

            int multimatchByEnsembl = counters.get("multimatchByEnsembl");
            if( multimatchByEnsembl!=0 ) {
                log.info("   Ensembl multimatch = " + Utils.formatThousands(multimatchByEnsembl));
            }


            if( idsToBeInserted.size() + idsToBeDeleted.size() + idsMatching.size() > 0 ) {
                log.info("");

                if (!idsToBeInserted.isEmpty()) {
                    log.info("  inserted " + getPipelineName() + " ids : " + Utils.formatThousands(idsToBeInserted.size()));
                }
                if (!idsToBeDeleted.isEmpty()) {
                    log.info("  deleted " + getPipelineName() + " ids : " + Utils.formatThousands(idsToBeDeleted.size()));
                }
                if (!idsMatching.isEmpty()) {
                    log.info("  matching " + getPipelineName() + " ids : " + Utils.formatThousands(idsMatching.size()));
                }
            }
        }

        idCounters.add(species, idsMatching.size() + idsToBeInserted.size());
        idCounters.add(species+"|inserted", idsToBeInserted.size());
        idCounters.add(species+"|deleted", idsToBeDeleted.size());

        idCounters.add(ALL_SPECIES, idsMatching.size() + idsToBeInserted.size());
        idCounters.add(ALL_SPECIES+"|inserted", idsToBeInserted.size());
        idCounters.add(ALL_SPECIES+"|deleted", idsToBeDeleted.size());
    }

    void parseRefSeqFile( Set<XdbId> idsIncoming, String localFile, String taxonId, String species, CounterPool counters ) throws Exception {
        // file content
        //Tab-separated file with RNAcentral ids, corresponding external ids,
        //NCBI taxon ids, RNA types (according to INSDC classification),
        //        and gene names.
        // URS0000008E6C	REFSEQ	NR_113675	7	    rRNA
        // URS00008120E8	REFSEQ	NR_131204	9606	lncRNA	XACT

        BufferedReader in = Utils.openReader(localFile);
        String line;
        while( (line=in.readLine())!=null ) {
            String[] cols = line.split("\t", -1);
            String rnaCentralId = cols[0];
            String tag = cols[1]; // must be 'REFSEQ'
            String accId = cols[2]; // RefSeq acc, must be 'NR_xxx..'
            String taxon = cols[3];
            String rnaType = cols[4];
            String geneSymbol = cols[5];

            if( !taxonId.equals(taxon) ) {
                continue;
            }
            if( !tag.equals("REFSEQ") ) {
                log.error("*** unexpected db tag: "+tag+";  was expecting:REFSEQ");
                continue;
            }
            counters.increment("linesProcessedForSpecies");

            List<Transcript> transcripts = dao.getTranscriptsByAccIdForActiveGenes(accId);
            if( transcripts.isEmpty() ) {

                List<Gene> genes = dao.getActiveGeneIdsForRefseqAcc(accId);
                if( genes.isEmpty() ) {
                    counters.increment("noMatchByRefSeq");
                    log.debug("-- no match for " + accId + " gene " + geneSymbol + "  species " + species);
                } else if( genes.size()==1 ) {
                    counters.increment("matchByRefSeq");

                    XdbId x = new XdbId();
                    x.setAccId(rnaCentralId);
                    x.setSrcPipeline(getPipelineName());
                    x.setRgdId(genes.get(0).getRgdId());
                    x.setXdbKey(getXdbKeyForRNACentral());
                    x.setCreationDate(new Date());
                    x.setModificationDate(new Date());
                    idsIncoming.add(x);
                } else {
                    counters.increment("multimatchByRefSeq");

                    String info = null;
                    for( Gene g: genes ) {
                        if( info==null ) {
                            info = g.getSymbol()+" (RGD:"+g.getRgdId()+")";
                        } else {
                            info += "  , "+g.getSymbol()+" (RGD:"+g.getRgdId()+")";
                        }
                    }
                    String msg = species+": "+accId+" matches multiple genes: "+info;
                    if( multimatchesLogged.add(msg) ) {
                        logMultimatch.debug(msg);
                    }
                }
            } else if( transcripts.size()==1 ) {
                counters.increment("matchByRefSeq");

                XdbId x = new XdbId();
                x.setAccId(rnaCentralId);
                x.setSrcPipeline(getPipelineName());
                x.setRgdId(transcripts.get(0).getGeneRgdId());
                x.setXdbKey(getXdbKeyForRNACentral());
                x.setCreationDate(new Date());
                x.setModificationDate(new Date());
                idsIncoming.add(x);
            } else {
                counters.increment("multimatchByRefSeq");

                String info = null;
                for( Transcript tr: transcripts ) {
                    if( info==null ) {
                        info = tr.getAccId()+" (RGD:"+tr.getRgdId()+")";
                    } else {
                        info += "  , "+tr.getAccId()+" (RGD:"+tr.getRgdId()+")";
                    }
                }
                String msg = species+": "+accId+" matches multiple transcripts: "+info;
                if( multimatchesLogged.add(msg) ) {
                    logMultimatch.debug(msg);
                }
            }
        }
        in.close();
    }

    void parseRgdFile( Set<XdbId> idsIncoming, String taxonId, String species, CounterPool counters ) throws Exception {

        // file content
        //Tab-separated file with RNAcentral ids, corresponding external ids,
        //NCBI taxon ids, RNA types (according to INSDC classification),
        //        and gene names.
        //URS0000013967	RGD	2325598	10116	pre_miRNA	Mir21
        //URS0000060CC3	RGD	727842	10116	snoRNA	LOC252890

        String localFile = downloadFile( getRgdMappingFile(), "data/rgd_mapping" );

        // RGD IDs in the file can be retired, withdrawn or not genes at all: match only active genes
        Map<Integer, Gene> activeGenes = dao.getActiveGenes(SpeciesType.RAT);

        BufferedReader in = Utils.openReader(localFile);
        String line;
        while( (line=in.readLine())!=null ) {
            String[] cols = line.split("\t", -1);
            String rnaCentralId = cols[0];
            String tag = cols[1]; // must be 'RGD'
            String accId = cols[2]; // RGD_ID
            String taxon = cols[3]; // must be '10116'
            String rnaType = cols[4];
            String geneSymbol = cols[5];

            if( !taxonId.equals(taxon) ) {
                continue;
            }
            if( !tag.equals("RGD") ) {
                log.error("*** unexpected db tag: "+tag+";  was expecting: RGD");
                continue;
            }
            counters.increment("linesProcessedForSpecies");

            int rgdId = Integer.parseInt(accId);
            Gene gene = activeGenes.get(rgdId);
            if( gene == null ) {

                // todo: consider adding matching by gene symbol
                counters.increment("noMatchByRgdId");
                log.debug("-- no match for " + accId + " gene " + geneSymbol + "  species " + species);

            } else {
                counters.increment("matchByRgdId");

                XdbId x = new XdbId();
                x.setAccId(rnaCentralId);
                x.setSrcPipeline(getPipelineName());
                x.setRgdId(rgdId);
                x.setXdbKey(getXdbKeyForRNACentral());
                x.setCreationDate(new Date());
                x.setModificationDate(new Date());
                idsIncoming.add(x);
            }
        }
        in.close();
    }

    void parseEnsemblFile( Set<XdbId> idsIncoming, String taxonId, String ensemblFile, String species, CounterPool counters ) throws Exception {

        // file content
        //Tab-separated file with RNAcentral ids, corresponding Ensembl transcript and gene ids,
        //and RNA types (according to INSDC classification)
        //URS000000252F   ENSEMBL ENST00000555924 9606    lncRNA  ENSG00000258428.5
        //URS0000002653   ENSEMBL ENST00000606988 9606    lncRNA  ENSG00000272516.1

        BufferedReader in = Utils.openReader(ensemblFile);
        String line;
        while( (line=in.readLine())!=null ) {
            String[] cols = line.split("\t", -1);
            String rnaCentralId = cols[0];
            String tag = cols[1]; // must be 'ENSEMBL'
            String ensemblTrId = cols[2]; // Ensembl transcript id, f.e. ENST00000606988
            String taxon = cols[3];
            String rnaType = cols[4];
            String accId = cols[5];

            if( !taxonId.equals(taxon) ) {
                continue;
            }
            if( !tag.equals("ENSEMBL") ) {
                log.error("*** unexpected db tag: "+tag+";  was expecting: ENSEMBL");
                continue;
            }
            counters.increment("linesProcessedForSpecies");

            int dotPos = accId.indexOf('.');
            String ensemblGeneId = dotPos>0 ? accId.substring(0, dotPos) : accId;

            List<Gene> genes = dao.getActiveGeneIdsForEnsemblAcc(ensemblGeneId);

            if( genes.isEmpty() ) {
                counters.increment("noMatchByEnsembl");
                log.debug("-- no match for " + ensemblTrId + " gene " + ensemblGeneId + "  species " + species);
            } else if( genes.size()==1 ) {
                counters.increment("matchByEnsembl");

                XdbId x = new XdbId();
                x.setAccId(rnaCentralId);
                x.setSrcPipeline(getPipelineName());
                x.setRgdId(genes.get(0).getRgdId());
                x.setXdbKey(getXdbKeyForRNACentral());
                x.setCreationDate(new Date());
                x.setModificationDate(new Date());
                idsIncoming.add(x);
            } else {
                counters.increment("multimatchByEnsembl");

                String info = null;
                for( Gene g: genes ) {
                    if( info==null ) {
                        info = g.getSymbol()+" (RGD:"+g.getRgdId()+")";
                    } else {
                        info += "  , "+g.getSymbol()+" (RGD:"+g.getRgdId()+")";
                    }
                }
                String msg = species+": "+ensemblGeneId+" matches multiple genes: "+info;
                if( multimatchesLogged.add(msg) ) {
                    logMultimatch.debug(msg);
                }
            }
        }
        in.close();
    }

    public void setVersion(String version) {
        this.version = version;
    }

    public String getVersion() {
        return version;
    }

    public void setPipelineName(String pipelineName) {
        this.pipelineName = pipelineName;
    }

    public String getPipelineName() {
        return pipelineName;
    }

    public void setXdbKeyForRNACentral(int xdbKeyForRNACentral) {
        this.xdbKeyForRNACentral = xdbKeyForRNACentral;
    }

    public int getXdbKeyForRNACentral() {
        return xdbKeyForRNACentral;
    }

    public void setRefSeqMappingFile(String refSeqMappingFile) {
        this.refSeqMappingFile = refSeqMappingFile;
    }

    public String getRefSeqMappingFile() {
        return refSeqMappingFile;
    }

    public String getRgdMappingFile() {
        return rgdMappingFile;
    }

    public void setRgdMappingFile(String rgdMappingFile) {
        this.rgdMappingFile = rgdMappingFile;
    }

    public String getEnsemblMappingFile() {
        return ensemblMappingFile;
    }

    public void setEnsemblMappingFile(String ensemblMappingFile) {
        this.ensemblMappingFile = ensemblMappingFile;
    }
}

