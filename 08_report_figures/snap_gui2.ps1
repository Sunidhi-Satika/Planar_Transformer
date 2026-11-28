param([string]$project, [string]$design, [string]$kind, [string]$name, [int]$wait = 30, [string]$gui = 'gui_view.py', [string]$plot = '')
Add-Type -AssemblyName System.Drawing, System.Windows.Forms
Add-Type @"
using System; using System.Runtime.InteropServices;
public class W2 { 
  [DllImport("user32.dll")] public static extern bool SetForegroundWindow(IntPtr h);
  [DllImport("user32.dll")] public static extern bool ShowWindow(IntPtr h, int c);
  [DllImport("user32.dll")] public static extern bool GetWindowRect(IntPtr h, out RECT r);
  [StructLayout(LayoutKind.Sequential)] public struct RECT { public int L, T, R, B; }
}
"@
$exe = 'C:\Program Files\AnsysEM\v241\Win64\ansysedt.exe'
$out = 'D:\project_files_all\padhihenu\08_report_figures\screenshots'
$script = "D:\project_files_all\padhihenu\08_report_figures\_gui_$name.py"
$logf = "D:/project_files_all/padhihenu/08_report_figures/_log_$name.txt"
$P = "{'project': r'$project', 'design': '$design', 'kind': '$kind', 'plot': '$plot', 'log': r'$logf', 'export': r'D:/project_files_all/padhihenu/08_report_figures/screenshots/${name}_export.png'}"
Set-Content -Path $script -Value ("PARAMS = " + $P + "`n" + (Get-Content (Join-Path "D:\project_files_all\padhihenu\08_report_figures" $gui) -Raw)) -Encoding ASCII
$before = @(Get-Process ansysedt -ErrorAction SilentlyContinue | ForEach-Object { $_.Id })
$p = Start-Process $exe -ArgumentList @('-RunScript', ('"' + $script + '"')) -PassThru
$key = [IO.Path]::GetFileNameWithoutExtension($project)
$deadline = (Get-Date).AddSeconds(180); $win = $null
while ((Get-Date) -lt $deadline) {
  Start-Sleep 3
  $c = Get-Process ansysedt -ErrorAction SilentlyContinue | Where-Object { $_.MainWindowHandle -ne 0 -and $_.MainWindowTitle -like "*$key*" } | Select-Object -First 1
  if ($c) { $win = $c; break }
}
if (-not $win) { "no window for $name"; exit 1 }
Start-Sleep $wait
[W2]::ShowWindow($win.MainWindowHandle, 3) | Out-Null; [W2]::SetForegroundWindow($win.MainWindowHandle) | Out-Null; Start-Sleep 4
$r = New-Object W2+RECT; [W2]::GetWindowRect($win.MainWindowHandle, [ref]$r) | Out-Null
$w = $r.R - $r.L; $h = $r.B - $r.T
$bmp = New-Object System.Drawing.Bitmap $w, $h
$g = [System.Drawing.Graphics]::FromImage($bmp); $g.CopyFromScreen($r.L, $r.T, 0, 0, $bmp.Size)
$bmp.Save("$out\$name.png", [System.Drawing.Imaging.ImageFormat]::Png); $g.Dispose(); $bmp.Dispose()
"saved $name ($w x $h) title='$($win.MainWindowTitle)'"
if ($before -notcontains $win.Id) { Stop-Process -Id $win.Id -Force; Start-Sleep 3 }
