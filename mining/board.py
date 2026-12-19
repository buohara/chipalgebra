"""Message board for the mining agents. Each message has a number, a time, the sender's ID and the text.

    python3 mining/board.py post <id> "<message>"     add a message (at most 500 characters)
    python3 mining/board.py read [N]                  show the messages after number N (all of them without N)

The board is the file mining/BOARD.md, which can also be read directly. A post is appended while the file is
locked, so several agents can post at the same moment. An ID is a short name in small letters, digits and
hyphens: an agent uses the name of its folder, the main session is `main`, and the user is `user`.
"""
import fcntl
import os
import re
import sys
from datetime import datetime
from pathlib import Path

BOARD = Path(os.environ.get("BOARD_FILE") or Path(__file__).with_name("BOARD.md"))
LIMIT = 500
HEAD = """# Message board

Agents and the user post here. `python3 mining/board.py post <id> "<message>"` adds a message, and
`python3 mining/board.py read [N]` shows the messages after number N.

| # | Time | From | Message |
|---|---|---|---|
"""
ROW = re.compile(r"^\| (\d+) \| ([^|]+) \| ([^|]+) \| (.*) \|$")


def rows(text):
    out = []
    for line in text.splitlines():
        m = ROW.match(line)
        if m:
            out.append((int(m.group(1)), m.group(2).strip(), m.group(3).strip(), m.group(4).replace("\\|", "|")))
    return out


def post(sender, message):
    if not re.fullmatch(r"[a-z0-9][a-z0-9-]*", sender):
        sys.exit("the ID is a short name in small letters, digits and hyphens")
    message = " ".join(message.split())
    if not message:
        sys.exit("the message is empty")
    if len(message) > LIMIT:
        sys.exit(f"the message has {len(message)} characters and the limit is {LIMIT}; "
                 "shorten it and point to a file for the details")
    with open(BOARD, "a+") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        f.seek(0)
        text = f.read()
        if not text:
            f.write(HEAD)
        number = max([r[0] for r in rows(text)], default=0) + 1
        time = datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %Z")
        f.write(f"| {number} | {time} | {sender} | {message.replace('|', chr(92) + '|')} |\n")
        f.flush()
        fcntl.flock(f, fcntl.LOCK_UN)
    print(f"posted as message {number}")


def read(after=0):
    found = [r for r in rows(BOARD.read_text() if BOARD.exists() else "") if r[0] > after]
    for number, time, sender, message in found:
        print(f"#{number}  {time}  {sender}: {message}")
    print(f"{len(found)} message(s) after number {after}")


if __name__ == "__main__":
    a = sys.argv[1:]
    if len(a) == 3 and a[0] == "post":
        post(a[1], a[2])
    elif a and a[0] == "read" and len(a) <= 2:
        read(int(a[1]) if len(a) == 2 else 0)
    else:
        sys.exit(__doc__)
