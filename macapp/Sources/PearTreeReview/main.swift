// PEAR-TREE Review — native macOS app (AppKit lifecycle, NSDocument per `.peartree`, SwiftUI content).
//   PearTreeReview [file.peartree …] [debug options, see DebugDriver.swift]
//   PearTreeReview --make-fixture-doc <goldDir> <reviews.sqlite|-> <treeFile|-> <out.peartree> [--rules-gold <json>]
import AppKit

let cliArgs = CommandLine.arguments
if let i = cliArgs.firstIndex(of: "--make-fixture-doc") {
    exit(FixtureDoc.run(Array(cliArgs[(i + 1)...])))
}

// launch arguments are options (see DebugDriver), not files to open; documents are opened by AppDelegate
UserDefaults.standard.register(defaults: ["NSTreatUnknownArgumentsAsOpen": "NO"])

MainActor.assumeIsolated {
    let app = NSApplication.shared
    let delegate = AppDelegate()
    app.delegate = delegate
    app.setActivationPolicy(.regular)
    withExtendedLifetime(delegate) { app.run() }
}
