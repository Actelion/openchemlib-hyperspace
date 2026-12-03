package com.idorsia.research.chem.hyperspace;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class SynthonAssemblyStereoTest {
    private StereoMolecule molecule(String smiles) throws Exception {
        var m=new StereoMolecule();new SmilesParser().parse(m,smiles);return m;
    }
    @Test void connectorReplacementPreservesBothGeometricIsomersAfterIdcodeRoundTrip() throws Exception {
        for(String direction:List.of("/","\\")) {
            var left=molecule("C/C=C"+direction+"[U]");var right=molecule("[U]Cl");
            String expected=new Canonizer(molecule("C/C=C"+direction+"Cl")).getIDCode();
            for(boolean roundTrip:List.of(false,true)) {
                var l=roundTrip?new IDCodeParser().getCompactMolecule(left.getIDCode()):new StereoMolecule(left);
                var r=roundTrip?new IDCodeParser().getCompactMolecule(right.getIDCode()):new StereoMolecule(right);
                String before=l.getIDCode();
                assertEquals(expected,new Canonizer(SynthonAssembler.assembleSynthons(List.of(l,r))).getIDCode(),direction+" roundTrip="+roundTrip);
                assertEquals(before,l.getIDCode(),"Assembly must not mutate source stereochemistry");
            }
        }
    }
    @Test void rigidPlacementPreservesBothTetrahedralConfigurations() throws Exception {
        for(String parity:List.of("@","@@")) {
            var l=molecule("[U][C"+parity+"](F)(Cl)Br");var r=molecule("[U]I");
            String expected=molecule("I[C"+parity+"](F)(Cl)Br").getIDCode();
            assertEquals(expected,SynthonAssembler.assembleSynthons(List.of(l,r)).getIDCode());
        }
    }
}
