default := '/d/Yandex.Disk/03. Преподавание/Эконометрика'


build uni lect='none':
	uv run py .factory/process.py ".factory/{{uni}}.toml" {{ if lect != 'none' { '-l ' + lect } else {''} }} -p .factory/blocks -o "{{uni}}/Лекции"

bookly uni:
	uv run py .factory/process.py ".factory/{{uni}}.toml" -bl -p .factory/blocks -o "{{uni}}"

book uni:
	uv run py .factory/process.py ".factory/{{uni}}.toml" -bt -p .factory/blocks -o "{{uni}}"

sync uni path=default:
	#!git-bash.exe
	set -euxo pipefail
	inuni=0
	blocks=(Лекции Семинары)

	ls "{{path}}" > /d/log.txt

	for blk in "${blocks[@]}"; do
		if [ ! -d "{{path}}/{{uni}}/${blk}" ]; then
			continue
		else
			inuni=1
		fi
		if [ ! -e "./{{uni}}/${blk}" ]; then mkdir -p "./{{uni}}/${blk}"; fi
		rsync -ahvzu --safe-links --exclude="*/" "{{path}}/{{uni}}/${blk}/" "./{{uni}}/${blk}/"
		rsync -ahvzu --safe-links --exclude="*/" "./{{uni}}/${blk}/" "{{path}}/{{uni}}/${blk}/"
	done

	if [ $inuni -eq 0 ]; then
		if [ ! -e "./{{uni}}" ]; then mkdir -p "./{{uni}}"; fi
		rsync -ahvzu --safe-links "{{path}}/{{uni}}/" "./{{uni}}/"
		rsync -ahvzu --safe-links "./{{uni}}/" "{{path}}/{{uni}}/"
	fi


sync-all path=default:
    just sync "МГТУ им. Баумана"
    just sync "МФТИ"
    just sync "МГУ"
    just sync ".data"
    just sync ".factory"
