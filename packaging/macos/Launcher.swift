// Compile with swiftc -O -target arm64-apple-macosx14.0 -framework AppKit Launcher.swift -o SingleCellInteractive
import AppKit
import Darwin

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

private final class AppDelegate: NSObject, NSApplicationDelegate {
    let server = Server()
    let window = NSWindow(contentRect: NSRect(x: 0, y: 0, width: 470, height: 228),
                          styleMask: [.titled, .closable, .miniaturizable], backing: .buffered, defer: false)
    let heading = NSTextField(labelWithString: "Starting the local server…")
    let message = NSTextField(wrappingLabelWithString: "First launch checks local R packages and downloads what is still needed. This can take a few minutes. The app opens in your browser. Keep this window open while you work.")
    let spinner = NSProgressIndicator()
    let openButton = NSButton()
    let quitButton = NSButton()

    func applicationDidFinishLaunching(_ notification: Notification) {
        let menu = NSMenu()
        let item = menu.addItem(withTitle: product, action: nil, keyEquivalent: "")
        item.submenu = NSMenu()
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
        spinner.stopAnimation(nil)
        spinner.isHidden = true
        heading.stringValue = "The app could not keep running"
        quitButton.title = "Quit"
        openButton.isEnabled = false
        message.isHidden = true
        let scroll = NSTextView.scrollableTextView()
        scroll.frame = message.frame
        if let details = scroll.documentView as? NSTextView {
            details.isEditable = false
            details.string = text
            details.scrollToEndOfDocument(nil)
        }
        window.contentView?.addSubview(scroll)
        window.makeKeyAndOrderFront(nil)
    }

    @objc private func quit() { NSApp.terminate(nil) }
    func applicationShouldTerminateAfterLastWindowClosed(_ sender: NSApplication) -> Bool { true }
    func applicationWillTerminate(_ notification: Notification) { server.stop() }
}

// Exercise the actual launch path without opening a window, browser or interactive session.
if ProcessInfo.processInfo.environment["SCI_LAUNCHER_TEST"] == "1" {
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
