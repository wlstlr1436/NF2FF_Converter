## ========================================================================
##  select_nfp_files.m
##  폴더 안의 .nfp 파일을 측정 단위로 묶고, 묶음마다 변환에 쓸 파일을 고른다
##
##  sel = select_nfp_files (folder)
##
##  입력:
##    folder - .nfp 파일이 들어 있는 폴더 (하위 폴더는 보지 않는다)
##
##  출력 (구조체 배열, 묶음 이름 순서):
##    sel(i).name    - 묶음 이름 (파일명에서 끝의 _P1/_P2 와 확장자를 뗀 것)
##    sel(i).file    - 사용할 파일 이름 (폴더 제외)
##    sel(i).path    - 사용할 파일의 전체 경로
##    sel(i).variant - 사용할 파일의 접미사 "P1", "P2", "" (접미사 없음)
##
##  선택 규칙:
##    - 파일명 끝이 _P1 또는 _P2 (대소문자 무관) 이면, 그것을 뗀 이름이 같은 파일을
##      한 묶음(같은 측정)으로 본다.
##    - 한 묶음에 P2 가 있으면 P2 (P2 는 P1 의 Roll 스텝을 포함한다), 없으면 P1,
##      둘 다 아니면 접미사 없는 파일 자체를 쓴다.
##    - 확장자는 .nfp (대소문자 무관). 파일이 없으면 빈 구조체 배열을 돌려준다.
##    - 한글(CP949) 파일명이 섞여도 안전하도록 regexp 는 쓰지 않는다.
## ========================================================================
function sel = select_nfp_files (folder)

  sel = struct ("name", {}, "file", {}, "path", {}, "variant", {});

  entries = dir (folder);

  ## .nfp 파일만 골라 묶음 이름과 접미사를 구한다
  names    = {};                       # 묶음 이름
  files    = {};                       # 파일 이름
  variants = {};                       # "P1", "P2", ""
  for i = 1:numel (entries)
    if (entries(i).isdir)
      continue;
    endif
    [~, stem, ext] = fileparts (entries(i).name);
    if (! strcmpi (ext, ".nfp"))
      continue;
    endif
    n = numel (stem);
    if (n > 3 && (strcmpi (stem(n-2:n), "_P1") || strcmpi (stem(n-2:n), "_P2")))
      names{end+1}    = stem(1:n-3);
      variants{end+1} = upper (stem(n-1:n));
    else
      names{end+1}    = stem;
      variants{end+1} = "";
    endif
    files{end+1} = entries(i).name;
  endfor

  if (isempty (names))
    return;
  endif

  ## 묶음마다 우선순위 P2 > P1 > 접미사 없음 으로 한 파일을 고른다
  [group_names, ~, group_idx] = unique (names);
  for g = 1:numel (group_names)
    members = find (group_idx == g);
    priority = ones (size (members));              # 접미사 없음 = 1
    for m = 1:numel (members)
      if (strcmp (variants{members(m)}, "P2"))
        priority(m) = 3;
      elseif (strcmp (variants{members(m)}, "P1"))
        priority(m) = 2;
      endif
    endfor
    [~, im] = max (priority);
    pick = members(im);
    sel(end+1) = struct ("name", group_names{g}, "file", files{pick}, ...
                         "path", fullfile (folder, files{pick}), "variant", variants{pick});
  endfor

endfunction
