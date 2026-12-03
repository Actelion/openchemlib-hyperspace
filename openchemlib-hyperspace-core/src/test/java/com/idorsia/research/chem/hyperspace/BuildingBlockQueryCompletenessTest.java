package com.idorsia.research.chem.hyperspace;

import com.actelion.research.chem.*;
import com.idorsia.research.chem.hyperspace.rawspace.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class BuildingBlockQueryCompletenessTest {
    private StereoMolecule molecule(String smiles) throws Exception {
        var m = new StereoMolecule(); new SmilesParser().parse(m, smiles); return m;
    }
    @Test void screeningRetainsAllNativeMatchesAcrossAndWithinFingerprintBuckets() throws Exception {
        var builder = RawSynthonSpace.builder("Public building-block completeness regression");
        List<String> smiles = List.of("[U]c1ccccc1", "[U]c1ncccc1", "[U]c1ccncc1", "[U]CC");
        List<RawSynthon> synthons = new ArrayList<>();
        for (int i = 0; i < smiles.size(); i++) synthons.add(RawSynthon.fromMolecule("r", 0, "left-" + i, molecule(smiles.get(i))));
        builder.addRawFragments("r", 0, synthons);
        builder.addRawFragments("r", 1, List.of(RawSynthon.fromMolecule("r", 1, "right", molecule("[U]CO"))));
        var space = RawSynthonSpaceAssembler.buildSynthonSpace(builder.build(), RawSynthonSpaceAssembler.BuildOptions.builder()
                .descriptorShortName("FragFp").descriptorBits(512).threads(1).validateReactions(true).build());
        var query = molecule("c1ccccc1"); query.setFragment(true);
        for (int a = 0; a < query.getAtoms(); a++) query.setAtomList(a, new int[]{6, 7}, false);
        Set<String> expected = new TreeSet<>();
        for (var synthon : space.getSynthonSet("r", 0)) {
            var target = new IDCodeParser().getCompactMolecule(synthon.idcode);
            var searcher = new SSSearcher(); searcher.setMol(query, target);
            if (searcher.isFragmentInMolecule()) expected.add(synthon.fragment_id);
        }
        assertEquals(3, expected.size());
        Set<String> found = new TreeSet<>();
        for (var hit : SynthonSpace.screen_building_blocks(space, new CachedDescriptorProvider("FragFp"), query, 1))
            for (var synthon : hit.hit_fragments.values()) found.add(synthon.fragment_id);
        assertEquals(expected, found);
    }
}
