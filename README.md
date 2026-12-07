# KodeBox Projects

Hands-on projects you can run on your own [KodeBox](https://app.kodekloud.com/play/dashboard/playgrounds)
server. Each one is a real piece of work you keep, not a lab that disappears when the
session ends.

Clone the repo on your server and follow the project's README:

```bash
git clone https://github.com/kodekloudhub/kodebox-projects.git
```

## Projects

| Project | What you build | Needs |
|---|---|---|
| [protein-lab](protein-lab/) | Predict a protein's 3D shape, break it with a single mutation, simulate both versions in water, then dock a drug library into the pocket | GPU server (AI on GPU) |

## How these are built

Every project assumes:

- **Your server keeps its files.** Download big model weights once; they're still there next week.
- **Work keeps running when you close the browser.** Long jobs save their progress and resume after a restart.
- **An hour a day is enough.** Each project is written to be picked up and put down.

Turn **Auto-Delete off** on any server you want to keep, or it is removed seven days
after you create it.

## Contributing a project

Add a top-level folder with:

```
your-project/
  README.md     what it is, what server it needs, the commands
  setup/        install script, idempotent, safe to re-run
  ...           whatever the project needs
```

Keep the README in plain language, name the server image and size it needs, and make
the install script safe to run twice.
