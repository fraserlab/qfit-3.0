#!/bin/bash
# Install or remove the launchd jobs that run the factory on this Mac.
# Usage: install.sh [install|uninstall|status]
#
#   issue     every hour
#   optimize  every night at 01:20
#   scout     every Monday at 02:10
#
# Jobs missed while the Mac was asleep run once when it wakes. To pause
# everything without uninstalling: touch factory/PAUSED in the main checkout.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$HERE/common.sh"
AGENTS="$HOME/Library/LaunchAgents"
PREFIX="org.qfit.factory"
DOMAIN="gui/$(id -u)"

plist() {  # plist <job> <schedule xml>
  cat <<PLIST
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
  <key>Label</key><string>$PREFIX.$1</string>
  <key>ProgramArguments</key>
  <array>
    <string>/bin/bash</string>
    <string>$FACTORY_REPO/factory/bin/run-job.sh</string>
    <string>$1</string>
  </array>
  <key>WorkingDirectory</key><string>$FACTORY_REPO</string>
  $2
  <key>ProcessType</key><string>Background</string>
  <key>StandardOutPath</key><string>$FACTORY_LOGS/launchd-$1.log</string>
  <key>StandardErrorPath</key><string>$FACTORY_LOGS/launchd-$1.log</string>
</dict>
</plist>
PLIST
}

case "${1:-install}" in
  install)
    mkdir -p "$AGENTS" "$FACTORY_LOGS"
    plist issue '<key>StartInterval</key><integer>3600</integer>' > "$AGENTS/$PREFIX.issue.plist"
    plist optimize '<key>StartCalendarInterval</key><dict><key>Hour</key><integer>1</integer><key>Minute</key><integer>20</integer></dict>' > "$AGENTS/$PREFIX.optimize.plist"
    plist scout '<key>StartCalendarInterval</key><dict><key>Weekday</key><integer>1</integer><key>Hour</key><integer>2</integer><key>Minute</key><integer>10</integer></dict>' > "$AGENTS/$PREFIX.scout.plist"
    for j in issue optimize scout; do
      launchctl bootout "$DOMAIN/$PREFIX.$j" 2>/dev/null || true
      launchctl bootstrap "$DOMAIN" "$AGENTS/$PREFIX.$j.plist"
      echo "installed $PREFIX.$j"
    done ;;
  uninstall)
    for j in issue optimize scout; do
      launchctl bootout "$DOMAIN/$PREFIX.$j" 2>/dev/null || true
      rm -f "$AGENTS/$PREFIX.$j.plist"
      echo "removed $PREFIX.$j"
    done ;;
  status)
    for j in issue optimize scout; do
      launchctl print "$DOMAIN/$PREFIX.$j" 2>/dev/null | grep -E '^\s*(state|last exit code|runs) =' | sed "s/^/$j: /" \
        || echo "$j: not installed"
    done
    [ -e "$FACTORY_REPO/factory/PAUSED" ] && echo "PAUSED (factory/PAUSED exists)" || true ;;
  *) echo "usage: install.sh [install|uninstall|status]" >&2; exit 2 ;;
esac
