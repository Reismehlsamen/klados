; Inno Setup script for the Windows setup program.
;
; Do not compile this file directly. Run
;     python installer/build.py --installer
; which builds the application folder first and passes name, version and source folder.
;
; The setup installs per user, without administrator rights.

#ifndef AppName
  #error AppName is not defined. Run "python installer/build.py --installer".
#endif
#ifndef AppVersion
  #error AppVersion is not defined. Run "python installer/build.py --installer".
#endif
#ifndef AppExeName
  #error AppExeName is not defined. Run "python installer/build.py --installer".
#endif
#ifndef SourceDir
  #error SourceDir is not defined. Run "python installer/build.py --installer".
#endif

[Setup]
; Identifies the application for updates and uninstall. Never change it.
AppId={{5F2EF4E5-A530-4DBD-A1B1-3F52939C0C2C}
AppName={#AppName}
AppVersion={#AppVersion}
AppVerName={#AppName} {#AppVersion}
; With PrivilegesRequired=lowest, {autopf} is the per-user programs folder
; (%LOCALAPPDATA%\Programs).
PrivilegesRequired=lowest
DefaultDirName={autopf}\{#AppName}
DisableProgramGroupPage=yes
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
UninstallDisplayIcon={app}\{#AppExeName}.exe
SetupIconFile=klados.ico
OutputDir=Output
OutputBaseFilename={#AppExeName}-{#AppVersion}-setup
Compression=lzma2
SolidCompression=yes
WizardStyle=modern
; Not signed. To sign it, configure a sign tool here
; (SignTool=...) and sign the executable in the application folder as well.

[Languages]
Name: "english"; MessagesFile: "compiler:Default.isl"
Name: "german"; MessagesFile: "compiler:Languages\German.isl"

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"; Flags: unchecked

[Files]
Source: "{#SourceDir}\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{autoprograms}\{#AppName}"; Filename: "{app}\{#AppExeName}.exe"
Name: "{autodesktop}\{#AppName}"; Filename: "{app}\{#AppExeName}.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\{#AppExeName}.exe"; Description: "{cm:LaunchProgram,{#StringChange(AppName, '&', '&&')}}"; Flags: nowait postinstall skipifsilent
; After an update that Klados started with "Install Now" (gui/updates.py: /RELAUNCH=1).
Filename: "{app}\{#AppExeName}.exe"; Flags: nowait; Check: RelaunchAfterUpdate

[Code]
function RelaunchAfterUpdate: Boolean;
begin
  Result := ExpandConstant('{param:RELAUNCH|0}') = '1';
end;
