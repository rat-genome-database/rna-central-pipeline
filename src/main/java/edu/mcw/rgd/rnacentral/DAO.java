package edu.mcw.rgd.rnacentral;

import edu.mcw.rgd.dao.impl.GeneDAO;
import edu.mcw.rgd.dao.impl.TranscriptDAO;
import edu.mcw.rgd.dao.impl.XdbIdDAO;
import edu.mcw.rgd.datamodel.Gene;
import edu.mcw.rgd.datamodel.Transcript;
import edu.mcw.rgd.datamodel.XdbId;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;

import java.util.*;

/**
 * @author mtutaj
 * @since 9/3/13
 * <p>
 * wrapper to handle all DAO code
 */
public class DAO {

    GeneDAO gdao = new GeneDAO();
    XdbIdDAO xdao = new XdbIdDAO();
    TranscriptDAO tdao = new TranscriptDAO();

    Logger logInserted = LogManager.getLogger("inserted");
    Logger logDeleted = LogManager.getLogger("deleted");

    public String getConnectionInfo() {
        return xdao.getConnectionInfo();
    }

    /**
     * get all active genes for given species (splice and allele genes are excluded)
     * @return map of gene RGD ID to gene
     */
    public Map<Integer, Gene> getActiveGenes(int speciesTypeKey) throws Exception {
        Map<Integer, Gene> genes = new HashMap<>();
        for( Gene g: gdao.getActiveGenes(speciesTypeKey) ) {
            genes.put(g.getRgdId(), g);
        }
        return genes;
    }

    /**
     * get transcripts for an accession id, restricted to transcripts whose gene is ACTIVE.
     * Transcripts belonging to inactive genes (OBJECT_STATUS != 'ACTIVE') are excluded so they
     * do not produce bogus 'matches multiple transcripts' multimatch warnings.
     */
    public List<Transcript> getTranscriptsByAccIdForActiveGenes(String accId) throws Exception {
        return tdao.getTranscriptByAccIdForActiveGenes(accId);
    }

    public List<XdbId> getRNACentralIds(int speciesTypeKey, String srcPipeline, int xdbKey) throws Exception {

        XdbId filter = new XdbId();
        filter.setXdbKey(xdbKey);
        filter.setSrcPipeline(srcPipeline);
        return xdao.getXdbIds(filter, speciesTypeKey);
    }

    public List<Gene> getActiveGeneIdsForRefseqAcc(String acc) throws Exception {
        return xdao.getActiveGenesByXdbId(XdbId.XDB_KEY_GENEBANKNU, acc);
    }

    public List<Gene> getActiveGeneIdsForEnsemblAcc(String acc) throws Exception {
        return xdao.getActiveGenesByXdbId(XdbId.XDB_KEY_ENSEMBL_GENES, acc);
    }

    /**
     * insert a bunch of XdbIds; duplicate entries are not inserted (with same RGD_ID,XDB_KEY,ACC_ID,SRC_PIPELINE)
     * @param xdbs list of XdbIds objects to be inserted
     * @return number of actually inserted rows
     * @throws Exception when unexpected error in spring framework occurs
     */
    public int insertXdbs(Collection<XdbId> xdbs) throws Exception {

        for( XdbId xdbId: xdbs ) {
            logInserted.debug(xdbId.dump("|"));
        }

        return xdao.insertXdbs(new ArrayList<>(xdbs));
    }

    /**
     * delete a list external ids (RGD_ACC_XDB rows);
     * if ACC_XDB_KEY is provided, it is used to delete the row;
     * else ACC_ID, RGD_ID, XDB_KEY and SRC_PIPELINE are used to locate and delete every row
     *
     * @param xdbIds list of external ids to be deleted
     * @return nr of rows deleted
     * @throws Exception when unexpected error in spring framework occurs
     */
    public int deleteXdbIds( Collection<XdbId> xdbIds ) throws Exception {

        for( XdbId xdbId: xdbIds ) {
            logDeleted.debug(xdbId.dump("|"));
        }

        return xdao.deleteXdbIds(new ArrayList<>(xdbIds));
    }

    public int updateModificationDate(Collection<XdbId> xdbIds) throws Exception {

        List<Integer> xdbKeys = new ArrayList<Integer>(xdbIds.size());
        for( XdbId xdbId: xdbIds ) {
            xdbKeys.add(xdbId.getKey());
        }
        return xdao.updateModificationDate(xdbKeys);
    }
}
