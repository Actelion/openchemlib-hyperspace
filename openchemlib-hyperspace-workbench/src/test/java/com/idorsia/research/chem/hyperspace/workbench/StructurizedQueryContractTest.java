package com.idorsia.research.chem.hyperspace.workbench;

import com.actelion.research.chem.*;
import com.fasterxml.jackson.databind.JsonNode;
import com.idorsia.research.chem.hyperspace.SynthonAssembler;
import com.idorsia.research.chem.hyperspace.mcp.WorkbenchRemote;
import com.idorsia.research.chem.hyperspace.rawspace.*;
import java.io.*;
import java.nio.file.*;
import java.time.Duration;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.junit.jupiter.api.Assumptions.assumeTrue;

/** Opt-in cross-repository test: fixtures are exported by Structurized through actual MCP calls.
 * No Structurized production dependency or supplier data is required. */
class StructurizedQueryContractTest {
    @TempDir Path temp;
    private static final List<String> LEFT = List.of("[U]CC", "[U]C(C)C", "[U]CO", "[U]C1CCCCC1",
            "[U]c1ccccc1", "[U]c1ncccc1", "[U]c1ccc(N)cc1", "[U]c1cnc(N)nc1");
    private static final List<String> RIGHT = List.of("[U]CO", "[U]CC", "[U]C(C)O", "[U]N");

    private StereoMolecule molecule(String smiles) throws Exception {
        StereoMolecule m = new StereoMolecule(); new SmilesParser().parse(m, smiles); return m;
    }
    private Map<String, StereoMolecule> products() throws Exception {
        Map<String, StereoMolecule> result = new TreeMap<>();
        for (String l : LEFT) for (String r : RIGHT) {
            StereoMolecule m = SynthonAssembler.assembleSynthons(List.of(molecule(l), molecule(r)));
            result.put(new Canonizer(m).getIDCode(), m);
        }
        for (String l : List.of("[U][C@](F)(Cl)Br", "[U][C@@](F)(Cl)Br")) {
            StereoMolecule m = SynthonAssembler.assembleSynthons(List.of(molecule(l), molecule("[U]I")));
            result.put(new Canonizer(m).getIDCode(), m);
        }
        for (String l : List.of("C/C=C/[U]", "C/C=C\\[U]")) {
            StereoMolecule m = SynthonAssembler.assembleSynthons(List.of(molecule(l), molecule("[U]Cl")));
            result.put(new Canonizer(m).getIDCode(), m);
        }
        return result;
    }
    private Path index() throws Exception {
        var builder = RawSynthonSpace.builder("Public Structurized query contract toy");
        for (int pos = 0; pos < 2; pos++) {
            List<RawSynthon> synthons = new ArrayList<>(); List<String> smiles = pos == 0 ? LEFT : RIGHT;
            for (int i = 0; i < smiles.size(); i++) synthons.add(RawSynthon.fromMolecule("coupling", pos, "s" + pos + "-" + i, molecule(smiles.get(i))));
            builder.addRawFragments("coupling", pos, synthons);
        }
        builder.addRawFragments("stereo", 0, List.of(
                RawSynthon.fromMolecule("stereo", 0, "stereo-a", molecule("[U][C@](F)(Cl)Br")),
                RawSynthon.fromMolecule("stereo", 0, "stereo-b", molecule("[U][C@@](F)(Cl)Br"))));
        builder.addRawFragments("stereo", 1, List.of(RawSynthon.fromMolecule("stereo", 1, "stereo-i", molecule("[U]I"))));
        builder.addRawFragments("geometric", 0, List.of(
                RawSynthon.fromMolecule("geometric", 0, "geometric-e", molecule("C/C=C/[U]")),
                RawSynthon.fromMolecule("geometric", 0, "geometric-z", molecule("C/C=C\\[U]"))));
        builder.addRawFragments("geometric", 1, List.of(RawSynthon.fromMolecule("geometric", 1, "geometric-cl", molecule("[U]Cl"))));
        var space = RawSynthonSpaceAssembler.buildSynthonSpace(builder.build(), RawSynthonSpaceAssembler.BuildOptions.builder()
                .descriptorShortName("FragFp").descriptorBits(512).threads(1).validateReactions(true).build());
        Path path = temp.resolve("query-contract.data");
        try (var out = new ObjectOutputStream(new GZIPOutputStream(Files.newOutputStream(path)))) { out.writeObject(space); }
        return path;
    }
    private JsonNode call(WorkbenchRemote remote, WorkbenchServer server, String operation, Map<String, Object> args) throws Exception {
        return remote.call(operation, args, server.application.store.snapshot().revision).path("result");
    }
    private JobService.Job terminal(WorkbenchServer server, String id) throws Exception {
        long deadline = System.nanoTime() + Duration.ofSeconds(60).toNanos();
        while (System.nanoTime() < deadline) {
            var job = server.application.jobs.get(id);
            if (Set.of("completed", "failed", "cancelled").contains(job.state())) { assertEquals("completed", job.state(), job.error()); return job; }
            Thread.sleep(10);
        }
        throw new AssertionError("Query contract search timed out");
    }

    @Test void portableQueriesMatchBothNativeExamplesAndFullyEnumeratedSpace() throws Exception {
        String fixturePath = System.getProperty("structurized.queryContract");
        assumeTrue(fixturePath != null, "Run Structurized QueryMcpToolsTest, then set -Dstructurized.queryContract=/absolute/path/query-contract.json");
        JsonNode contract = WorkspaceStore.JSON.readTree(Path.of(fixturePath).toFile());
        assertEquals("structurized-query-contract/v1", contract.path("schema").asText());
        assertEquals(18, contract.path("queries").size());
        Path index = index(); Map<String, StereoMolecule> products = products();
        Map<String, Object> report = new LinkedHashMap<>();
        try (var server = new WorkbenchServer(temp.resolve("workspace"), 0, temp.resolve("frontend"))) {
            var app = server.application;
            var asset = app.assets.register(app.store.snapshot().revision, "test", app.assets.inspect(index, AssetService.Kind.SUBSTRUCTURE_INDEX), "Contract toy", null, null, null, "v1", "Public synthetic literals");
            app.assets.load(app.store.snapshot().revision, "test", asset.id(), null);
            var remote = new WorkbenchRemote(temp.resolve("workspace/connection.json"));
            for (JsonNode fixture : contract.path("queries")) {
                String name = fixture.path("name").asText(); JsonNode portable = fixture.path("portable_query");
                assertTrue(portable.path("fragment").asBoolean());
                JsonNode imported = call(remote, server, "query.create", Map.of("name", name, "format", "idcode", "structure", portable.path("idcode").asText(), "fragment", true));
                String queryId = imported.at("/query/id").asText();
                assertEquals(portable.path("idcode").asText(), imported.at("/query/document/idcode").asText(), name);
                List<String> examples = new ArrayList<>(); for (JsonNode e : fixture.path("examples")) examples.add(e.path("smiles").asText());
                JsonNode actualExamples = call(remote, server, "query.test", Map.of("queryId", queryId, "examples", examples));
                for (int i = 0; i < examples.size(); i++) assertEquals(fixture.path("examples").get(i).path("matches").asBoolean(), actualExamples.get(i).path("matches").asBoolean(), name + ": " + examples.get(i));
                StereoMolecule query = QueryChemistry.parse(app.queries.revision(queryId).document());
                Set<String> expected = new TreeSet<>();
                for (var product : products.entrySet()) { var searcher = new SSSearcher(); searcher.setMol(query, product.getValue()); if (searcher.isFragmentInMolecule()) expected.add(product.getKey()); }
                if (name.equals("stereo")) assertEquals(1, expected.size(), "Exactly one enantiomer must match in the stereo synthon reaction");
                if (name.equals("bond_stereo")) assertEquals(1, expected.size(), "Exactly one geometric isomer must match");
                JsonNode started = call(remote, server, "search.substructure", Map.of("queryId", queryId, "assetIds", List.of(asset.id()), "threads", 1, "familyLimit", 1000));
                var searchJob = terminal(server, started.path("id").asText());
                var families = app.substructure.families(searchJob.runId(), 0, 200);
                assertFalse(app.results.getRun(searchJob.runId()).diagnostics().path("familyLimitReached").asBoolean(), name);
                Set<String> found = new TreeSet<>();
                if (!families.items().isEmpty()) {
                    JsonNode expansion = call(remote, server, "search.expand", Map.of("runId", searchJob.runId(), "familyIds", families.items().stream().map(SubstructureService.Family::id).toList(), "maxProducts", 20_000));
                    var expanded = terminal(server, expansion.path("id").asText());
                    assertFalse(app.results.getRun(expanded.runId()).diagnostics().path("attemptLimitReached").asBoolean(), name);
                    for (var hit : app.results.all(expanded.runId())) found.add(hit.document().idcode());
                }
                assertEquals(expected, found, "Differential search: " + name);
                report.put(name, Map.of("expectedUniqueProducts", expected.size(), "foundUniqueProducts", found.size(), "retainedFamilies", families.total()));
            }
        }
        Files.createDirectories(Path.of("target"));
        WorkspaceStore.JSON.writeValue(Path.of("target/structurized-query-contract-report.json").toFile(), report);
    }
}
