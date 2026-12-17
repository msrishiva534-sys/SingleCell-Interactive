// Compile with swiftc -O -target arm64-apple-macosx14.0 -framework AppKit Launcher.swift -o SingleCellInteractive
import AppKit
import Darwin
import Security

private let product = "SingleCell Interactive"

// Let macOS choose a free ephemeral port on IPv4 loopback. The R launcher only
// binds to this interface, so a remote computer cannot use the setup wizard.
private func localPort() -> UInt16? {
    let fd = socket(AF_INET, SOCK_STREAM, 0)
    guard fd >= 0 else { return nil }
    defer { close(fd) }
    var address = sockaddr_in()
    address.sin_len = UInt8(MemoryLayout<sockaddr_in>.size)
    address.sin_family = sa_family_t(AF_INET)
    address.sin_addr.s_addr = inet_addr("127.0.0.1")
    var length = socklen_t(address.sin_len)
    let bound = withUnsafeMutablePointer(to: &address) {
        $0.withMemoryRebound(to: sockaddr.self, capacity: 1) {
            bind(fd, $0, length) == 0 && getsockname(fd, $0, &length) == 0
        }
    }
    let port = UInt16(bigEndian: address.sin_port)
    return bound && port >= 49152 ? port : nil
}

// Keep the server lifetime independent of browser tabs. All callbacks run on
// the main queue, including the headless integration test.
private final class Server {
    private var pid: pid_t = 0
    private let log = Pipe()
    private var recent = Data()
    private var timer: DispatchSourceTimer?
    private var signals = [DispatchSourceSignal]()
    private var probe: URLSessionDataTask?
    private(set) var page: URL?
    var onReady: (URL) -> Void = { _ in }
    var onError: (String) -> Void = { _ in }
    var onQuit: () -> Void = {}

    // No browser session, credentials or disk cache are needed to poll localhost.
    private lazy var session: URLSession = {
        let config = URLSessionConfiguration.ephemeral
        config.urlCredentialStorage = nil
        config.httpCookieStorage = nil
        config.urlCache = nil
        config.connectionProxyDictionary = [:]
        config.timeoutIntervalForResource = 5
        return URLSession(configuration: config)
    }()

    func start() {
        guard let port = localPort(), let url = URL(string: "http://127.0.0.1:\(port)/") else {
            return onError("Could not reserve a local port. Quit and reopen the app.")
        }
        guard let path = Bundle.main.resourceURL?.appendingPathComponent("launch").path,
              FileManager.default.isExecutableFile(atPath: path) else {
            return onError("The launch script is missing or cannot run. Copy the complete app to Applications and try again.")
        }
        // Pass the executable and port separately. No shell parsing of the app path.
        let code = spawn(path, port)
        try? log.fileHandleForWriting.close()
        guard code == 0 else {
            pid = 0
            return onError("Could not start the local server. " + String(cString: strerror(code)))
        }
        // Install signal handlers after spawning, so the child inherits normal termination.
        for sig in [SIGINT, SIGTERM, SIGHUP] {
            signal(sig, SIG_IGN)
            let source = DispatchSource.makeSignalSource(signal: sig, queue: .main)
            source.setEventHandler { [weak self] in self?.onQuit() }
            source.resume()
            signals.append(source)
        }
        let clock = DispatchSource.makeTimerSource(queue: .main)
        clock.schedule(deadline: .now(), repeating: .milliseconds(250))
        clock.setEventHandler { [weak self] in self?.tick(url) }
        timer = clock
        clock.resume()
    }

    private func spawn(_ path: String, _ port: UInt16) -> Int32 {
        let input = log.fileHandleForReading.fileDescriptor
        let output = log.fileHandleForWriting.fileDescriptor
        guard fcntl(input, F_SETFL, O_NONBLOCK) >= 0 else { return errno }
        var actions: posix_spawn_file_actions_t?
        var attrs: posix_spawnattr_t?
        guard posix_spawn_file_actions_init(&actions) == 0 else { return ENOMEM }
        defer { posix_spawn_file_actions_destroy(&actions) }
        guard posix_spawnattr_init(&attrs) == 0 else { return ENOMEM }
        defer { posix_spawnattr_destroy(&attrs) }
        // A new process group allows Stop to reach R and workers started by R.
        guard posix_spawnattr_setpgroup(&attrs, 0) == 0,
              posix_spawnattr_setflags(&attrs, Int16(POSIX_SPAWN_SETPGROUP | POSIX_SPAWN_CLOEXEC_DEFAULT)) == 0,
              posix_spawn_file_actions_addopen(&actions, STDIN_FILENO, "/dev/null", O_RDONLY, 0) == 0,
              posix_spawn_file_actions_adddup2(&actions, output, STDOUT_FILENO) == 0,
              posix_spawn_file_actions_adddup2(&actions, output, STDERR_FILENO) == 0 else { return EINVAL }
        let argv = [strdup(path), strdup(String(port)), nil]
        defer { argv.forEach { free($0) } }
        return posix_spawn(&pid, path, &actions, &attrs, argv, environ)
    }

    // Bound both the work per tick and the diagnostic text kept in memory.
    private func drain() {
        var bytes = [UInt8](repeating: 0, count: 8192)
        for _ in 0..<32 {
            let n = read(log.fileHandleForReading.fileDescriptor, &bytes, bytes.count)
            if n <= 0 { break }
            recent.append(contentsOf: bytes.prefix(n))
            if recent.count > 4096 { recent.removeFirst(recent.count - 4096) }
        }
    }

    private func tick(_ url: URL) {
        guard pid > 1 else { return }
        drain()
        var status: Int32 = 0
        if waitpid(pid, &status, WNOHANG) == pid {
            drain()
            let signum = status & 127
            let why = signum == 0 ? "exit code \(status >> 8)" : "signal \(signum)"
            let tail = String(decoding: recent, as: UTF8.self).trimmingCharacters(in: .whitespacesAndNewlines)
            stop()
            return onError("The local server stopped (\(why)).\n\n" + tail)
        }
        guard page == nil, probe == nil else { return }
        // An open socket alone is insufficient. Wait for the actual app HTML.
        probe = session.dataTask(with: url) { [weak self] data, response, _ in
            let ready = (response as? HTTPURLResponse)?.statusCode == 200 && response?.url == url &&
                data?.range(of: Data(product.utf8)) != nil
            DispatchQueue.main.async {
                guard let self, self.pid > 1 else { return }
                self.probe = nil
                if ready {
                    self.page = url
                    self.onReady(url)
                }
            }
        }
        probe?.resume()
    }

    func stop() {
        guard pid > 1 else { return }
        timer?.cancel()
        signals.forEach { $0.cancel() }
        probe?.cancel()
        session.invalidateAndCancel()
        let group = pid
        pid = 0
        page = nil
        // Allow a brief shutdown period, then reap a process that ignored TERM.
        kill(-group, SIGTERM)
        for _ in 0..<40 {
            _ = waitpid(group, nil, WNOHANG)
            if kill(-group, 0) != 0 && errno == ESRCH { return }
            usleep(25_000)
        }
        kill(-group, SIGKILL)
        _ = waitpid(group, nil, WNOHANG)
    }
}

private struct StorageError: LocalizedError {
    let errorDescription: String?
    init(_ message: String) { errorDescription = message }
}

private enum InstalledApp {
    static let folders = [
        URL(fileURLWithPath: "/Applications", isDirectory: true),
        FileManager.default.homeDirectoryForCurrentUser.appendingPathComponent("Applications")
    ]

    private static func canonical(_ url: URL?) -> String? {
        guard let url, let resolved = realpath(url.path, nil) else { return nil }
        defer { free(resolved) }
        return String(cString: resolved)
    }

    static func location(in directories: [URL] = folders) throws -> URL {
        let app = Bundle.main.bundleURL
        guard directories.contains(where: { $0.appendingPathComponent(product + ".app").path == app.path }),
              canonical(app) == app.path,
              Bundle.main.bundleIdentifier == "io.github.msrishiva534-sys.SingleCellInteractive",
              canonical(Bundle.main.executableURL) ==
                app.appendingPathComponent("Contents/MacOS/SingleCellInteractive").path,
              try app.resourceValues(forKeys: [.volumeIsReadOnlyKey]).volumeIsReadOnly == false else {
            throw StorageError("Only the installed copy in /Applications or your home Applications folder can be moved to Trash here. Do not run Uninstall from a disk image.")
        }
        return app
    }

    static func moveToTrash(_ approved: URL, in directories: [URL] = folders,
                            using move: (URL) throws -> Void) throws {
        let app = try location(in: directories)
        let moved = StorageError("The app moved. Check its location in Finder.")
        var before = stat(), after = stat()
        guard app.path == approved.path, lstat(app.path, &before) == 0 else { throw moved }
        try checkContents()
        // Reject a replacement at the same path during verification.
        guard lstat(app.path, &after) == 0, before.st_dev == after.st_dev,
              before.st_ino == after.st_ino else { throw moved }
        try move(app)
    }

    static func checkContents() throws {
        // Bind the validation to this running process, then check its complete
        // resource seal. An ad hoc signature detects changes, not the publisher.
        let app = Bundle.main.bundleURL
        let changed = StorageError("The app could not be verified. Check for additional or changed files in the app before removing it in Finder.")
        var running: SecCode?
        var code: SecStaticCode?
        var path: CFURL?
        let flags = SecCSFlags(rawValue: kSecCSStrictValidate | kSecCSCheckNestedCode | kSecCSCheckAllArchitectures)
        guard SecCodeCopySelf([], &running) == errSecSuccess, let running,
              SecCodeCheckValidity(running, [], nil) == errSecSuccess,
              SecCodeCopyStaticCode(running, [], &code) == errSecSuccess, let code,
              SecCodeCopyPath(code, [], &path) == errSecSuccess, let path,
              (path as URL).path == app.path,
              SecStaticCodeCheckValidity(code, flags, nil) == errSecSuccess else { throw changed }

        // Signing excludes some paths such as .DS_Store and empty directories.
        // Compare every entry to the list sealed by the build, including hidden files.
        let inventory = app.appendingPathComponent("Contents/Resources/BundlePaths")
        let entries = try Data(contentsOf: inventory).split(separator: 0)
        var paths = Set(entries.map { String(decoding: $0, as: UTF8.self) })
        paths.formUnion(["Contents/_CodeSignature", "Contents/_CodeSignature/CodeResources"])
        let found = try FileManager.default.subpathsOfDirectory(atPath: app.path)
        guard paths.count == found.count, paths == Set(found) else { throw changed }
    }
}

private struct StorageCLI {
    struct Group {
        let id, label: String
        let bytes: Int64
        let removable, protected: Int
    }

    private let known = Set(["basic", "extra", "python", "references", "models", "demos"])
    private let invalid = StorageError("Storage information was incomplete. Review the installed files and try again.")

    // This invokes only the bundled storage helper, never run.R or a shell.
    private func run(_ arguments: [String]) throws -> String {
        try InstalledApp.checkContents()
        guard let resources = Bundle.main.resourceURL else { throw invalid }
        let runtime = resources.appendingPathComponent("runtime")
        let helper = Process()
        helper.executableURL = runtime.appendingPathComponent("bin/Rscript")
        helper.currentDirectoryURL = resources.appendingPathComponent("project")
        helper.arguments = ["--vanilla", "tools/storage.R"] + arguments
        var env = ProcessInfo.processInfo.environment
        env["RHOME"] = runtime.path
        env["PATH"] = runtime.path + "/bin:/usr/bin:/bin:/usr/sbin:/sbin"
        for key in ["R_LIBS", "R_LIBS_USER", "R_LIBS_SITE"] { env[key] = "/dev/null" }
        env["R_QPDF"] = runtime.appendingPathComponent("bin/qpdf").path
        env["LANG"] = "en_US.UTF-8"
        env["LC_CTYPE"] = "en_US.UTF-8"
        env["PIP_NO_CACHE_DIR"] = "1"
        helper.environment = env
        let output = Pipe()
        helper.standardInput = FileHandle.nullDevice
        helper.standardOutput = output
        helper.standardError = output
        try helper.run()
        let data = output.fileHandleForReading.readDataToEndOfFile()
        helper.waitUntilExit()
        let message = String(decoding: data, as: UTF8.self).trimmingCharacters(in: .newlines)
        guard helper.terminationReason == .exit, helper.terminationStatus == 0 else {
            throw StorageError(message.isEmpty ? "The storage helper could not finish." : message)
        }
        return message
    }

    func list() throws -> [Group] {
        var seen = Set<String>()
        return try run(["--list"]).split(separator: "\n").map { line in
            let fields = line.split(separator: "\t", omittingEmptySubsequences: false).map(String.init)
            guard fields.count == 5, known.contains(fields[0]), seen.insert(fields[0]).inserted,
                  !fields[1].isEmpty, let bytes = Int64(fields[2]), bytes >= 0,
                  let count = Int(fields[3]), count >= 0,
                  let kept = Int(fields[4]), kept >= 0 else { throw invalid }
            return Group(id: fields[0], label: fields[1], bytes: bytes, removable: count, protected: kept)
        }
    }

    private func selection(_ ids: [String]) throws -> String {
        guard !ids.isEmpty, Set(ids).count == ids.count, Set(ids).isSubset(of: known) else { throw invalid }
        return ids.joined(separator: ",")
    }

    private func valid(_ token: String) -> Bool {
        token.utf8.count == 64 && token.allSatisfy { $0.isHexDigit }
    }

    func preview(_ ids: [String]) throws -> (token: String, summary: String) {
        let response = try run(["--preview", selection(ids)]).split(separator: "\n", maxSplits: 1).map(String.init)
        guard response.count == 2, valid(response[0]), !response[1].isEmpty else { throw invalid }
        return (response[0], response[1])
    }

    func remove(_ ids: [String], token: String) throws -> String {
        guard valid(token) else { throw invalid }
        let message = try run(["--remove", selection(ids), token])
        guard !message.isEmpty else { throw invalid }
        return message
    }
}

private final class AppDelegate: NSObject, NSApplicationDelegate {
    let server = Server()
    let window = NSWindow(contentRect: NSRect(x: 0, y: 0, width: 470, height: 228),
                          styleMask: [.titled, .closable, .miniaturizable], backing: .buffered, defer: false)
    let heading = NSTextField(labelWithString: "Starting the local server…")
    let message = NSTextField(wrappingLabelWithString: "First launch checks local R packages and downloads what is still needed. This can take a few minutes. The app opens in your browser. Keep this window open while you work.")
    let spinner = NSProgressIndicator()
    let openButton = NSButton()
    let quitButton = NSButton()
    private let storage = StorageCLI()
    private var storageBusy = false
    private var stopped = false
    private var errorView: NSScrollView?

    func applicationDidFinishLaunching(_ notification: Notification) {
        let menu = NSMenu()
        let item = menu.addItem(withTitle: product, action: nil, keyEquivalent: "")
        item.submenu = NSMenu()
        item.submenu?.addItem(withTitle: "Manage Storage…", action: #selector(manageStorage), keyEquivalent: "").target = self
        item.submenu?.addItem(withTitle: "Uninstall " + product + "…", action: #selector(uninstall), keyEquivalent: "").target = self
        item.submenu?.addItem(.separator())
        item.submenu?.addItem(withTitle: "Quit " + product, action: #selector(NSApplication.terminate(_:)), keyEquivalent: "q")
        NSApp.mainMenu = menu
        window.title = product
        window.isReleasedWhenClosed = false
        guard let view = window.contentView else { return }
        heading.font = .systemFont(ofSize: 19, weight: .semibold)
        heading.frame = NSRect(x: 26, y: 169, width: 380, height: 30)
        spinner.frame = NSRect(x: 408, y: 168, width: 32, height: 32)
        spinner.style = .spinning
        spinner.startAnimation(nil)
        message.frame = NSRect(x: 26, y: 72, width: 420, height: 90)
        message.isSelectable = true
        message.font = .systemFont(ofSize: 14)
        openButton.title = "Open in Browser"
        openButton.action = #selector(openPage)
        openButton.isEnabled = false
        openButton.keyEquivalent = "\r"
        openButton.frame = NSRect(x: 298, y: 21, width: 154, height: 34)
        quitButton.title = "Stop and Quit"
        quitButton.action = #selector(quit)
        quitButton.frame = NSRect(x: 17, y: 21, width: 132, height: 34)
        for button in [openButton, quitButton] {
            button.bezelStyle = .rounded
            button.target = self
        }
        for control in [heading, spinner, message, openButton, quitButton] as [NSView] {
            view.addSubview(control)
        }
        window.center()
        window.makeKeyAndOrderFront(nil)
        NSApp.activate(ignoringOtherApps: true)
        server.onReady = { [weak self] _ in self?.openPage() }
        server.onError = { [weak self] text in self?.showError(text) }
        server.onQuit = { [weak self] in self?.quit() }
        server.start()
    }

    @objc private func openPage() {
        guard let url = server.page else { return }
        spinner.stopAnimation(nil)
        spinner.isHidden = true
        openButton.isEnabled = true
        heading.stringValue = "Running on this Mac"
        message.stringValue = "Keep this window open. Export your results before quitting. Closing this window ends the local session.\n\n" + url.absoluteString
        if !NSWorkspace.shared.open(url) {
            message.stringValue = "Copy this address into your browser to open the app.\n\n" + url.absoluteString
        }
    }

    private func showError(_ text: String) {
        stopped = true
        spinner.stopAnimation(nil)
        spinner.isHidden = true
        heading.stringValue = "The app could not keep running"
        quitButton.title = "Quit"
        openButton.isEnabled = false
        message.isHidden = true
        let scroll = NSTextView.scrollableTextView()
        errorView = scroll
        scroll.frame = message.frame
        if let details = scroll.documentView as? NSTextView {
            details.isEditable = false
            details.string = text
            details.scrollToEndOfDocument(nil)
        }
        window.contentView?.addSubview(scroll)
        window.makeKeyAndOrderFront(nil)
    }

    private func confirm(_ title: String, _ text: String, _ action: String,
                         destructive: Bool = false, accessory: NSView? = nil) -> Bool {
        let alert = NSAlert()
        alert.messageText = title
        alert.informativeText = text
        alert.accessoryView = accessory
        alert.alertStyle = destructive ? .warning : .informational
        alert.addButton(withTitle: "Cancel").keyEquivalent = "\r"
        alert.addButton(withTitle: action).hasDestructiveAction = destructive
        return alert.runModal() == .alertSecondButtonReturn
    }

    private func inform(_ title: String, _ text: String, warning: Bool = false) {
        let alert = NSAlert()
        alert.messageText = title
        alert.informativeText = text
        alert.alertStyle = warning ? .warning : .informational
        alert.runModal()
    }

    private func stopForStorage() {
        server.stop()
        window.makeKeyAndOrderFront(nil)
        stopped = true
        errorView?.removeFromSuperview()
        message.isHidden = false
        message.stringValue = "Quit and reopen the app to start a new session. You can also use Manage Storage or Uninstall in the app menu."
        openButton.isEnabled = false
        quitButton.title = "Quit"
    }

    // Keep the launcher responsive during package scans and bundle verification.
    private func performStorage<T>(_ title: String, work: @escaping () throws -> T,
                                   done: @escaping (T) -> Void) {
        storageBusy = true
        heading.stringValue = title
        spinner.isHidden = false
        spinner.startAnimation(nil)
        quitButton.isEnabled = false
        window.standardWindowButton(.closeButton)?.isEnabled = false
        DispatchQueue.global(qos: .userInitiated).async {
            let result = Result { try work() }
            DispatchQueue.main.async {
                self.storageBusy = false
                self.heading.stringValue = "Local session stopped"
                self.spinner.stopAnimation(nil)
                self.spinner.isHidden = true
                self.quitButton.isEnabled = true
                self.window.standardWindowButton(.closeButton)?.isEnabled = true
                switch result {
                case .success(let value): done(value)
                case .failure(let error):
                    self.inform("Could not complete the request", error.localizedDescription, warning: true)
                }
            }
        }
    }

    @objc private func manageStorage() {
        guard !storageBusy else { return }
        if !stopped {
            guard confirm("Stop the local session to manage storage?",
                          "Export your results first. Stopping ends work in all tabs of this session. Quit other copies of the app and source sessions too. You will see a preview before anything is removed.",
                          "Stop and Review") else { return }
        }
        stopForStorage()
        performStorage("Checking installed files…", work: {
            try self.storage.list()
        }, done: chooseStorage)
    }

    private func chooseStorage(_ groups: [StorageCLI.Group]) {
        guard !groups.isEmpty else {
            return inform("Manage Storage", "No installed packages or downloads were found.")
        }
        let options = groups.map { group -> NSButton in
            let size = ByteCountFormatter.string(fromByteCount: group.bytes, countStyle: .file)
            let title = "\(group.label) • \(size) • \(group.removable) removable • \(group.protected) protected"
            let option = NSButton(checkboxWithTitle: title, target: nil, action: nil)
            option.state = .off
            option.isEnabled = group.removable > 0
            return option
        }
        let stack = NSStackView(views: options)
        stack.orientation = .vertical
        stack.alignment = .leading
        stack.spacing = 10
        stack.setFrameSize(stack.fittingSize)
        let note = "Choose categories to review. Estimated sizes include protected items, which will stay in place. The app prepares Basic packages again when you reopen it."
        guard confirm("Manage Storage", note, "Preview Removal", accessory: stack) else { return }
        let selected = zip(groups, options).compactMap { group, option in
            option.state == .on && option.isEnabled ? group.id : nil
        }
        guard !selected.isEmpty else {
            return inform("No categories selected", "Nothing was removed.")
        }
        performStorage("Preparing removal preview…", work: {
            try self.storage.preview(selected)
        }) { preview in
            guard self.confirm("Permanently remove these items?",
                               preview.summary + "\n\nThis cannot be undone. The app itself will stay installed.",
                               "Remove Permanently", destructive: true) else { return }
            self.performStorage("Removing selected items…", work: {
                try self.storage.remove(selected, token: preview.token)
            }) { report in
                self.inform("Storage cleanup finished", report)
            }
        }
    }

    @objc private func uninstall() {
        guard !storageBusy else { return }
        let target: URL
        do { target = try InstalledApp.location() }
        catch { return inform("Cannot uninstall this copy", error.localizedDescription, warning: true) }
        let detail = "Export your results first. This will stop the local session, move only the following app to Trash and quit.\n\n" +
            target.path + "\n\nFor installed packages and downloads, use Manage Storage first."
        guard confirm("Uninstall " + product + "?", detail, "Move App to Trash", destructive: true) else { return }
        stopForStorage()
        performStorage("Checking app before uninstall…", work: {
            try InstalledApp.moveToTrash(target) { app in
                try FileManager.default.trashItem(at: app, resultingItemURL: nil)
            }
        }) { self.quit() }
    }

    func applicationShouldTerminate(_ sender: NSApplication) -> NSApplication.TerminateReply {
        storageBusy ? .terminateCancel : .terminateNow
    }

    @objc private func quit() { NSApp.terminate(nil) }
    func applicationShouldTerminateAfterLastWindowClosed(_ sender: NSApplication) -> Bool { true }
    func applicationWillTerminate(_ notification: Notification) { server.stop() }
}

#if !SCI_STORAGE_TEST
// Exercise the actual launch path without opening a window, browser or interactive session.
if ProcessInfo.processInfo.environment["SCI_LAUNCHER_TEST"] == "1" {
    // Exercise the real signed bundle and bundled R, without invoking removal.
    if ProcessInfo.processInfo.environment["SCI_STORAGE_CHECK"] == "1" {
        do {
            for group in try StorageCLI().list() {
                print(group.id, group.removable, group.protected)
            }
            exit(0)
        } catch {
            fputs(error.localizedDescription + "\n", stderr)
            exit(1)
        }
    }
    let server = Server()
    server.onReady = { url in
        print("READY", url.absoluteString)
        server.stop()
        exit(0)
    }
    server.onError = { text in
        fputs(text + "\n", stderr)
        exit(1)
    }
    server.onQuit = { server.stop(); exit(2) }
    DispatchQueue.main.asyncAfter(deadline: .now() + 180) {
        server.stop()
        fputs("Timed out waiting for the local app.\n", stderr)
        exit(3)
    }
    server.start()
    dispatchMain()
} else {
    let application = NSApplication.shared
    let delegate = AppDelegate()
    application.setActivationPolicy(.regular)
    application.delegate = delegate
    withExtendedLifetime(delegate) { application.run() }
}
#endif
