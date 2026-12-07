// swift-tools-version:5.10
import PackageDescription

// One module per worker-owned area (see SPEC.md). Build a single module with
//   swift build --target <Module> --scratch-path .build-<Module>
let lib: (String, [Target.Dependency]) -> [Target] = { name, deps in
    [.target(name: name, dependencies: deps, path: "Sources/\(name)"),
     .testTarget(name: "\(name)Tests", dependencies: [.target(name: name)] + deps, path: "Tests/\(name)Tests")]
}

let package = Package(
    name: "PearTreeReview",
    platforms: [.macOS(.v14)],
    products: [
        .executable(name: "PearTreeReview", targets: ["PearTreeReview"]),
        .executable(name: "ptreview", targets: ["ptreview"]),
    ],
    targets:
        lib("PTBase", []) +
        lib("PTModels", ["PTBase"]) +
        lib("PTAlign", ["PTBase"]) +
        lib("PTGenome", ["PTBase"]) +
        lib("PTTree", ["PTBase", "PTModels"]) +
        lib("PTStore", ["PTBase", "PTModels"]) +
        lib("PTImport", ["PTBase"]) +
        lib("PTRules", ["PTBase"]) +
        lib("PTReconstruct", ["PTBase", "PTModels", "PTAlign"]) +
        lib("PTLocus", ["PTBase", "PTModels", "PTAlign", "PTGenome", "PTStore", "PTImport", "PTTree", "PTRules", "PTReconstruct"]) +
        [
            .executableTarget(name: "ptreview",
                              dependencies: ["PTBase", "PTModels", "PTStore", "PTLocus", "PTRules", "PTTree", "PTReconstruct"],
                              path: "Sources/ptreview"),
            .executableTarget(name: "PearTreeReview",
                              dependencies: ["PTBase", "PTModels", "PTStore", "PTLocus", "PTRules", "PTTree", "PTReconstruct"],
                              path: "Sources/PearTreeReview"),
        ]
)
