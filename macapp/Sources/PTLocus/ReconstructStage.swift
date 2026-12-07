// ReconstructStage — glue between the import and PTReconstruct's two phases:
//   prepare (per locus, in the parallel `loci` stage, needs the raw reads): the whole reconstruction except the
//           genome-wide placements; the partial result is written to the document AT ONCE and only the small
//           job skeleton (placement targets) stays in memory;
//   finish  (after the run-wide minimap2 batch): the stored partial is read back, completed with the
//           placements of the job's queries and stored again.
import Foundation
import PTBase
import PTModels
import PTGenome
import PTImport
import PTStore
import PTReconstruct

/// hs1 sequence access for PTReconstruct (genome.Genome.fetch: upper case, clipped, "" when empty/unknown).
public struct TwoBitContext: ReconstructionContext {
    public let genome: TwoBit
    public init(genome: TwoBit) { self.genome = genome }
    public func fetch(contig: String, start: Int, end: Int) -> String { genome.fetch(contig, start, end) }
}

struct ReconJob {
    var queries: [MapQuery]
    var job: ReconstructionJob
}

final class ReconstructStage: @unchecked Sendable {
    let builder: LocusBuilder
    let context: TwoBitContext
    private var parked: [String: ReconstructionJob] = [:]
    private let lock = NSLock()

    init(builder: LocusBuilder) { self.builder = builder; context = TwoBitContext(genome: builder.genome) }

    static func rawInput(_ raw: RawLocus) -> ReconstructionRawInput {
        ReconstructionRawInput(reads: raw.reads.map {
            ReconstructionRead(side: $0.side, role: $0.role, sample: $0.sample, frag: $0.frag, r12: $0.r12, seq: $0.seq)
        }, gap: raw.gap, kind: raw.kind)
    }

    /// Phase 1 (CPU, no genome index): the job and the sequences it wants placed.
    func prepare(raw: RawLocus, detail: LocusDetail) -> ReconJob? {
        let job = Reconstructor.prepare(detail: detail, raw: Self.rawInput(raw), library: builder.rte, context: context,
                                        parallel: false)
        let qs = job.genomeQueries.map { q in
            MapQuery(seq: q.seq, site: q.siteContig.map { MapSite(contig: $0, pos: q.sitePos) })
        }
        return ReconJob(queries: qs, job: job)
    }

    /// Stores the partial result and keeps only the job skeleton.
    func park(_ id: String, _ r: ReconJob, store: DocumentStore) throws {
        try store.putReconstruction(r.job.partial)
        var j = r.job
        j.partial = Reconstruction(id: j.partial.id, patient: nil, lift: j.partial.lift, discovery: nil,
                                   annotationClass: nil, families: [])
        lock.lock(); parked[id] = j; lock.unlock()
    }

    /// Phase 2. nil when there is no job for `id`. `placements` nil = no genome map (the Python with no index).
    func finish(_ id: String, store: DocumentStore, placements: [GenomePlacement?]?, mapState: String) throws -> Reconstruction? {
        lock.lock(); let j = parked.removeValue(forKey: id); lock.unlock()
        guard var job = j, let partial = try store.reconstruction(id) else { return nil }
        job.partial = partial
        return Reconstructor.finish(job, placements: placements ?? [])
    }
}

extension DocumentStore {
    /// GET api/reconstruct/<id> as server.get_reconstruction returns it (review / somatic / annotation_override
    /// added to the stored result; timings nil).
    public func displayReconstruction(_ id: String) throws -> Reconstruction? {
        guard var r = try reconstruction(id) else { return nil }
        r.review = review(id) ?? .unreviewed
        r.somatic = somaticRow(id)
        r.annotationOverride = annotation(id)
        return r
    }
}
