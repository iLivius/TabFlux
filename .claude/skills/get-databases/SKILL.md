---
name: get-databases
description: "Helps get what TabFlux downloads by itself: says whether the cFMD profiles and the TabPFN weights are on this machine, with size, source and config key, proposes where the cFMD profiles go, gives the steps for the TabPFN licence and key, and lets a download happen only after the user agrees to it. Use it when check-setup reports missing weights, profiles or a missing key, or when the user asks which databases or downloads TabFlux needs."
---

# get-databases

TabFlux needs no database that is installed by hand. It downloads two things by itself, each only when the config asks for it:

- **the TabPFN weights**, the trained model of TabPFN (876 MB), when `tabpfn` is in `methods.pick`. They need a licence and a key;
- **the cFMD profiles**, the species tables of public food metagenomes (5 to 14 MB), with `input.source: cfmd`.

## When to use

- `check-setup` reports `TabPFN weights`, `TABPFN_NO_BROWSER` or `cFMD profiles` as WARN or FAIL.
- The user asks which databases or downloads are needed, how big they are or how to get them.

## Steps

1. Run `python tools/preflight.py --config <config file> --databases-only`. Use the config the user has named.
2. List what is missing: its name, size, source and the config key that belongs to it (`references/databases.md`).
3. cFMD profiles:
   1. Choose the folder with the user. Propose one folder per machine, outside every output folder, and reuse it for all cFMD runs: the next run then finds the files and downloads only what is new. If the profiles already lie elsewhere on this machine, propose that folder if the user may write to it: TabFlux writes into it in every run. The folder goes into `input.cfmd.cache_dir` through the `configure` skill.
   2. Check the free space on that disk. If the space is short, say so and stop.
   3. Say what the download is, where it goes and how big it is. Wait for the user's yes.
   4. After the yes, run the check of the config (`configure` skill, step 8): it fetches the profiles. There is no command that only downloads.
4. TabPFN weights, version v3.5. There is no command to fetch them: step 13 of a run downloads them at TabPFN's first fit, into the model cache (`~/.cache/tabpfn`, unless the user set another folder). Check the free space there, and give the user these steps, which only they can do:
   1. Log in or register at <https://platform.priorlabs.ai>, and read and accept the TabPFN-3.5 licence under **Licenses**. It allows testing, evaluation and non-commercial research.
   2. Create a key under **API Keys**. The site shows it only once and asks when it should expire. The default is 30 days, and an expired key fails like a wrong one.
   3. Write two lines into `~/.Renviron` in an editor: `TABPFN_TOKEN=<the key>` and `TABPFN_NO_BROWSER=1`, with no comment after a value. The key never goes into this chat or into a config.
   4. Without a licence, TabFlux works with its other learners: take `tabpfn` out of `methods.pick` (`configure` skill).
5. TabPFN weights of another version: `references/databases.md`.
6. Run the command of step 1 again and report the result. A key that is set is not yet a key that works: TabPFN tests it only when it downloads, in step 13. The weights are kept, so later runs need no key.

## Confirm with the user

- The download of the cFMD profiles: what, where, how big.
- The folder they go into.
- A launch that will download the TabPFN weights: say so, with the size, when you show the plan (`run` skill).

## Never

- Never download without a yes to that download.
- Never write into, change or delete a folder that already holds weights or profiles.
- Never fetch the weights in another way, and never copy them or a key to another place or person: they are licensed. Tell the user where to get them.
- Never ask for a key or token in the chat, and never print one. Never open an `.Renviron` file.
- Never run a clean-up script.

## References

- `.claude/skills/get-databases/references/databases.md`: sources, sizes, folders and config keys.
