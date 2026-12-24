[[alle]]
Genome {VERSION}
Research use only. Not a medical device.

FIRST START
[[macos-app]]
1. Move Genome.app to your Applications folder.
2. Open it once. macOS blocks it because the program is not registered with Apple.
3. Open System Settings, Privacy & Security, and click "Open Anyway" next to Genome.
   This is needed only once.

Command line: Genome.app/Contents/MacOS/genome --help
[[macos]]
This package has no window yet, it runs in the Terminal.
1. Open the Terminal and change into this folder: type "cd ", drag the folder into the
   window and press Return.
2. Allow the programs once, macOS blocks them because they are not registered with Apple:
   xattr -dr com.apple.quarantine .
3. Start:
   ./genome --help
[[windows-app]]
Double-click genome-app.exe. If Windows shows "Windows protected your PC", click
"More info" and "Run anyway". This is needed only once.

Command line: genome.exe --help
[[windows]]
This package has no window yet, it runs in the Terminal. Right-click in this folder, choose
"Open in Terminal" and type:
   .\genome.exe --help
[[linux-app]]
Start ./genome-app, or ./genome --help on the command line.
[[linux]]
This package has no window yet. On the command line:
   ./genome --help
[[alle]]

CONTENTS
Keep the programs together: genome looks for its tools in the folder "tools" next to it.
tools.lock.json lists every tool with version, commit and checksum.
The reference genome and the HLA and KIR databases are not included.
All computation runs on this computer.
Licenses of all built-in components: folder LICENSES.
