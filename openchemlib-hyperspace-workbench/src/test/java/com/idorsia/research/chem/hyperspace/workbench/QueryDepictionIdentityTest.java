package com.idorsia.research.chem.hyperspace.workbench;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class QueryDepictionIdentityTest {
    @Test void alignmentToANonStereoQueryMustNotChangeGeometricIsomerIdentity() throws Exception {
        var query=QueryChemistry.importStructure("smiles","CC",true,null);
        for(String smiles:List.of("C/C=C/Cl","C/C=C\\Cl")) {
            var m=new StereoMolecule();new SmilesParser().parse(m,smiles);
            String identity=new Canonizer(m).getIDCode();
            var hit=ResultService.makeHit("test",smiles,"asset",null,null,List.of(),m,query,true,Map.of(),Map.of());
            assertEquals(identity,hit.document().idcode(),smiles);
        }
    }
}
