.bm_openfreemap_provider <- "OpenStreetMap via OpenFreeMap/OpenMapTiles"

.bm_bounds <- function(x, region=NULL) {
  if (inherits(x, "trafficmap_data")) return(traffic_road_extents(x, region))
  if (inherits(x, "bdynets_od_pairs") && !is.null(x$all_nodes)) x <- x$all_nodes
  if (inherits(x,"od_aggregation")) x <- x$nodes
  if (is.list(x) && !is.data.frame(x) && !is.null(x$nodes)) x <- x$nodes
  if (is.data.frame(x)) {
    x <- as.data.frame(x)
    if (all(c("longitude","latitude") %in% names(x))) x <- as.matrix(x[,c("longitude","latitude")])
    else if (all(c("lon","lat") %in% names(x))) x <- as.matrix(x[,c("lon","lat")])
    else stop("Coordinate tables require longitude/latitude or lon/lat fields.",call.=FALSE)
  }
  .tm_assert(is.matrix(x) && is.numeric(x) && ncol(x)==2L,
    "Supply coordinates, a traffic object, an OD object or explicit bounds")
  list(.tm_extent_coordinates(x))
}

# Match the preparation tool's tile zoom and compare equivalent wrapped extents.
.bm_openfreemap_zoom <- function(bounds) {
  mercator <- function(lat) asinh(tan(lat * pi / 180)) / (2 * pi)
  span <- max(diff(bounds[1:2]) / 360, diff(mercator(bounds[3:4])))
  max(0L, min(14L, floor(log2(6 / span))))
}

.bm_openfreemap_covers <- function(outer, inner) {
  shifts <- 360 * (round((outer[1L] - inner[1L]) / 360) + (-1:1))
  slack <- 1e-10
  outer[3L] <= inner[3L] + slack && outer[4L] >= inner[4L] - slack &&
    any(outer[1L] <= inner[1L] + shifts + slack & outer[2L] >= inner[2L] + shifts - slack)
}

.bm_openfreemap_record <- function(path) {
  tryCatch({
    base <- suppressWarnings(jsonlite::read_json(path, simplifyVector = FALSE))
    bounds <- unlist(base$provenance$bounds, use.names = FALSE)
    zoom <- base$provenance$zoom
    if (!identical(base$provenance$provider, .bm_openfreemap_provider) ||
        !is.numeric(zoom) || length(zoom) != 1L || !is.finite(zoom) ||
        zoom != floor(zoom) || zoom < 0 || zoom > 14) return(NULL)
    .tm_validate_extent(bounds)
    list(base = base, bounds = bounds, zoom = zoom,
      area = diff(bounds[1:2]) * diff(bounds[3:4]))
  }, error = function(e) NULL)
}

.bm_read_openfreemap <- function(boxes, cache_dir) {
  files <- list.files(cache_dir, pattern = "[.]geojson([.]gz)?$", ignore.case = TRUE, full.names = TRUE)
  records <- Filter(Negate(is.null), lapply(files, .bm_openfreemap_record))
  priority <- order(vapply(records, function(record) record$zoom, numeric(1)),
    vapply(records, function(record) record$area, numeric(1)))
  lapply(boxes, function(bounds) {
    zoom <- .bm_openfreemap_zoom(bounds)
    for (record in records[priority]) {
      if (record$zoom >= zoom && .bm_openfreemap_covers(record$bounds, bounds)) {
        base <- tryCatch(.tm_basemap(record$base), error = function(e) NULL)
        if (!is.null(base)) return(base)
      }
    }
    NULL
  })
}

.bm_merge_openfreemap <- function(parts) {
  parts <- unique(parts)
  if (length(parts) == 1L) return(parts[[1L]])
  features <- unique(unlist(lapply(parts, function(base) base$features), recursive = FALSE))
  layer <- function(feature) {
    context <- feature$properties$context
    if (!is.character(context) || length(context) != 1L) context <- "transportation"
    match(context, c("water", "waterway", "transportation", "place"), nomatch = 3L)
  }
  rank <- function(feature) {
    rank <- feature$properties$label_rank
    if (is.numeric(rank) && length(rank) == 1L && is.finite(rank)) rank else 0
  }
  order_at <- order(vapply(features, layer, integer(1)), vapply(features, rank, numeric(1)))
  provenance <- lapply(parts, function(base) base$provenance)
  providers <- unique(vapply(provenance, function(source) source$provider, ""))
  attribution <- unique(vapply(parts, function(base) base$attribution, ""))
  list(type = "FeatureCollection", features = as.list(features[order_at]),
    attribution = paste(attribution, collapse = " | "),
    provenance = list(provider = paste(providers, collapse = " | "), requests = provenance))
}

.bm_prepare_openfreemap <- function(boxes, cache_dir, refresh, timeout, python) {
  .tm_assert(is.character(python) && length(python) == 1L && !is.na(python) && nzchar(python),
    "OpenFreeMap preparation needs Python 3 and mapbox-vector-tile. See the input guide.")
  script <- system.file("scripts", "acquire-osm.py", package = "bdynets", mustWork = TRUE)
  extents <- tempfile("basemap-extents-", fileext = ".json")
  pointer <- tempfile("basemap-path-")
  on.exit(unlink(c(extents, pointer)), add = TRUE)
  jsonlite::write_json(boxes, extents, digits = NA)
  args <- c(shQuote(c(script, extents, cache_dir)), "--path-file", shQuote(pointer),
    if (refresh) "--refresh")
  output <- suppressWarnings(system2(python, args, stdout = TRUE, stderr = TRUE, timeout = timeout))
  .tm_assert(is.null(attr(output, "status")) && file.exists(pointer),
    paste(c("OpenFreeMap background preparation failed.", output), collapse = "\n"))
  .tm_basemap(readLines(pointer, n = 1L, warn = FALSE))
}

# Translate a continuous display extent to ordinary Overpass query boxes.
.bm_query_boxes <- function(bounds) {
  if (bounds[1L] >= -180 && bounds[2L] <= 180) return(list(bounds))
  west <- (bounds[1L] + 180) %% 360 - 180
  east <- west + diff(bounds[1:2])
  latitude <- bounds[3:4]
  if (east <= 180) return(list(c(west, east, latitude)))
  list(c(west, 180, latitude), c(-180, east - 360, latitude))
}

.bm_hash <- function(x) {
  # XDR v2 has a fixed representation across supported R releases. Its
  # writer-version field describes the serializer, rather than the content.
  bytes<-serialize(x,NULL,version=2)
  bytes[7:10]<-raw(4L)
  .bm_md5(bytes)
}
.bm_md5 <- function(bytes) {
  p<-tempfile("basemap-identity-");on.exit(unlink(p),add=TRUE)
  writeBin(bytes,p);unname(tools::md5sum(p))
}
.bm_legacy_hash <- function(x,info) {
  # v1 hashed the complete XDR v3 stream, including the R writer version
  # and native-encoding header. Reconstruct those fields from the RDS file
  # before comparing its checksum; never accept unverified legacy geometry.
  .tm_assert(identical(info$version,3L)&&identical(info$format,"xdr")&&
    is.character(info$native_encoding)&&length(info$native_encoding)==1L,
    "Invalid basemap cache; unsupported legacy serialization")
  version<-as.integer(strsplit(as.character(info$writer_version),".",fixed=TRUE)[[1]])
  .tm_assert(length(version)==3L&&!anyNA(version),"Invalid basemap cache; missing legacy writer version")
  bytes<-serialize(x,NULL,version=3)
  bytes[7:10]<-writeBin(version[1]*65536L+version[2]*256L+version[3],raw(),size=4,endian="big")
  n<-readBin(bytes[15:18],"integer",n=1L,size=4,endian="big")
  encoding<-charToRaw(info$native_encoding)
  bytes<-c(bytes[1:14],writeBin(length(encoding),raw(),size=4,endian="big"),
    encoding,bytes[seq.int(19L+n,length(bytes))])
  .bm_md5(bytes)
}
.bm_cache_key <- function(bounds,selector) {
  .bm_hash(list(schema=2L,bounds=bounds,selector=selector))
}
.bm_cache_validate <- function(cached,path,coverage=FALSE) {
  invalid<-"Invalid basemap cache; refresh it rather than using altered geometry"
  .tm_assert(is.list(cached)&&is.character(cached$schema)&&length(cached$schema)==1L&&
    cached$schema%in%c("trafficmap-basemap-cache-v1","trafficmap-basemap-cache-v2")&&
    is.numeric(cached$bounds)&&length(cached$bounds)==4L&&all(is.finite(cached$bounds))&&
    is.character(cached$selector)&&length(cached$selector)==1L&&!is.na(cached$selector)&&
    is.character(cached$checksum)&&length(cached$checksum)==1L&&!is.na(cached$checksum),invalid)
  expected<-if(identical(cached$schema,"trafficmap-basemap-cache-v1")) {
    .bm_legacy_hash(cached$basemap,infoRDS(path))
  } else {
    .tm_assert(identical(cached$checksum_format,"md5-xdr-v2-without-writer-v1"),invalid)
    .bm_hash(cached$basemap)
  }
  .tm_assert(identical(cached$checksum,expected),invalid)
  .tm_basemap(cached$basemap)
  source<-cached$basemap$provenance
  if(!is.list(source))source<-list()
  has_bounds<-!is.null(source$bounds)
  has_query<-!is.null(source$query)
  has_classes<-"highway_classes"%in%names(source)
  .tm_assert((!coverage||(has_bounds&&has_query&&has_classes))&&
    (!has_bounds||identical(source$bounds,unname(cached$bounds)))&&
    (!has_query||(is.character(source$query)&&identical(source$query,cached$query)))&&
    (!has_classes||identical(cached$selector,.bm_selector(source$highway_classes))),
    "Invalid basemap cache; request metadata does not match the verified source")
  cached
}
.bm_cache_read <- function(path) {
  cached<-tryCatch(readRDS(path),error=function(e)stop("Invalid basemap cache; unreadable RDS",call.=FALSE))
  .bm_cache_validate(cached,path)
}
.bm_covers <- function(outer,inner) {
  all(outer[c(1,3)]<=inner[c(1,3)])&&all(outer[c(2,4)]>=inner[c(2,4)])
}
.bm_cache_find <- function(path, cache_dir, bounds, selector) {
  files <- list.files(cache_dir, pattern = "^osm-[[:xdigit:]]{32}[.]rds$",
    full.names = TRUE)
  # Check the canonical cache first, then any older file with the same extent.
  if (file.exists(path)) files <- c(path, setdiff(files, path))
  enclosing <- NULL
  area <- Inf
  for (candidate in files) {
    cached <- tryCatch(suppressWarnings(readRDS(candidate)), error = function(e) NULL)
    if (!is.list(cached) || !identical(cached$selector, selector)) next
    box <- cached$bounds
    if (!is.numeric(box) || length(box) != 4L || !all(is.finite(box)) ||
        !.bm_covers(box, bounds)) next
    exact <- identical(box, bounds)
    candidate_area <- (box[2L] - box[1L]) * (box[4L] - box[3L])
    if (!exact && candidate_area >= area) next

    checked <- tryCatch(.bm_cache_validate(cached, candidate, coverage = !exact),
      error = function(e) NULL)
    if (is.null(checked)) next
    if (exact) return(checked)
    enclosing <- checked
    area <- candidate_area
  }
  if (!is.null(enclosing)) enclosing$basemap$provenance$requested_bounds <- bounds
  enclosing
}

.bm_cache_save <- function(cached,cache_dir) {
  path<-file.path(cache_dir,paste0("osm-",.bm_cache_key(cached$bounds,cached$selector),".rds"))
  cached$schema<-"trafficmap-basemap-cache-v2"
  cached$checksum_format<-"md5-xdr-v2-without-writer-v1"
  cached$checksum<-.bm_hash(cached$basemap)
  dir.create(cache_dir,recursive=TRUE,showWarnings=FALSE)
  .tm_assert(dir.exists(cache_dir),"Basemap cache directory is unavailable")
  temporary<-tempfile("basemap-cache-",tmpdir=cache_dir);on.exit(unlink(temporary),add=TRUE)
  saveRDS(cached,temporary,compress="xz",version=2)
  .tm_assert(file.rename(temporary,path),"Unable to save basemap cache")
  path
}
.bm_migrate_cache <- function(path,cache_dir=dirname(path)) {
  # Explicit migration leaves the source file and every basemap field intact.
  cached<-.bm_cache_read(path)
  target<-file.path(cache_dir,paste0("osm-",.bm_cache_key(cached$bounds,cached$selector),".rds"))
  if(file.exists(target)) {
    existing<-.bm_cache_read(target)
    .tm_assert(identical(existing$bounds,cached$bounds)&&identical(existing$selector,cached$selector)&&
      identical(existing$basemap,cached$basemap)&&identical(existing$query,cached$query),
      "Invalid basemap cache; migration target contains different content")
    return(target)
  }
  .bm_cache_save(cached,cache_dir)
}
.bm_highway_filter <- function(classes) {
  if(is.null(classes))return('["highway"]')
  paste0('["highway"~"^(',paste(classes,collapse="|"),')$"]')
}
.bm_selector <- function(classes) {
  if(is.null(classes))return("osm-highway-skel-geom-v1")
  paste0("osm-scale-highway-v1:",.bm_highway_filter(classes))
}
.bm_detail <- function(bounds,road_classes,detail,view_size) {
  .tm_validate_extent(bounds)
  .tm_assert(is.character(detail)&&length(detail)==1L&&!is.na(detail)&&detail%in%c("auto","all"),"detail must be auto or all")
  .tm_assert(is.numeric(view_size)&&length(view_size)==2L&&all(is.finite(view_size))&&all(view_size>0),"view_size must contain positive pixel width and height")
  .tm_assert(is.character(road_classes),"road_classes must use OSM highway strings; missing values mean unknown")
  known<-road_classes[!is.na(road_classes)&nzchar(road_classes)]
  span<-c(diff(bounds[1:2])/360,diff(asinh(tan(bounds[3:4]*pi/180)))/(2*pi))
  zoom<-max(0L,min(19L,as.integer(floor(log2(min(view_size/(256*span)))))))
  standard<-c("motorway","trunk","primary","secondary","tertiary","unclassified","residential","living_street","service","pedestrian","track","bus_guideway","busway","escape","raceway","footway","bridleway","steps","corridor","path","cycleway","construction","proposed","elevator","services","rest_area",paste0(c("motorway","trunk","primary","secondary","tertiary"),"_link"))
  unknown<-anyNA(road_classes)||any(!nzchar(road_classes))||any(!known%in%standard)
  classes<-c("motorway","trunk")
  if(zoom>=8L)classes<-c(classes,"primary")
  if(zoom>=9L)classes<-c(classes,"secondary")
  if(zoom>=10L)classes<-c(classes,"tertiary")
  classes<-c(classes,paste0(classes,"_link"))
  if(zoom>=12L)classes<-c(classes,"residential","unclassified")
  if(zoom>=13L)classes<-c(classes,"living_street","cycleway","bridleway","track")
  classes<-sort(unique(c(classes,known)))
  all_roads<-detail=="all"||unknown||zoom>=14L
  if(all_roads)classes<-NULL
  list(zoom=zoom,classes=classes,filter=.bm_highway_filter(classes),view_size=unname(view_size),
    rule=if(unknown)"All highway types: input road types are unknown" else if(detail=="all")"All highway types: explicitly requested" else "Scale detail plus every declared input highway type")
}
.bm_query <- function(bounds,timeout,classes=NULL) {
  b<-format(unname(bounds[c(3,1,4,2)]),digits=15,scientific=FALSE,trim=TRUE)
  box<-paste0("(",paste(b,collapse=","),");")
  selection<-if(is.null(classes))paste0('way["highway"]',box) else paste0("(",
    paste0('way["highway"="',classes,'"]',box,collapse=""),");")
  paste0('[out:json][timeout:',min(90L,as.integer(timeout)),'];',selection,'out skel geom;')
}
.bm_response <- function(path) {
  header<-readBin(path,"raw",n=2L)
  con<-if(identical(header,as.raw(c(31,139))))gzfile(path,"rb") else file(path,"rb")
  on.exit(close(con),add=TRUE)
  response<-jsonlite::fromJSON(con,simplifyVector=FALSE)
  .tm_assert(is.list(response)&&is.list(response$elements)&&is.null(response$remark),paste("Incomplete basemap response",response$remark))
  response
}
.bm_request <- function(query,endpoint,timeout) {
  url<-paste0(endpoint,if(grepl('?',endpoint,fixed=TRUE))'&' else '?','data=',utils::URLencode(query,reserved=TRUE))
  temp<-tempfile("osm-response-",fileext=".json");on.exit(unlink(temp),add=TRUE)
  handle<-curl::new_handle(useragent="bdynets/0.1 coordinate-based research map",
    accept_encoding="gzip",timeout=timeout)
  result<-curl::curl_fetch_disk(url,temp,handle=handle)
  if(result$status_code!=200L) {
    lines<-if(file.exists(temp))readLines(temp,n=100L,warn=FALSE) else character()
    relevant<-grepl("runtime error|parse error|dispatcher|timed out|timeout|capacity|busy|error",lines,ignore.case=TRUE)
    detail<-gsub("<[^>]+>"," ",paste(if(any(relevant))lines[relevant] else lines,collapse=" "))
    stop(paste("HTTP",result$status_code,substr(detail,1,1000)),call.=FALSE)
  }
  response<-.bm_response(temp)
  list(data=response,md5=unname(tools::md5sum(temp)),endpoint=endpoint)
}
.bm_one <- function(bounds,level,cache_dir,offline,refresh,endpoints,timeout,detail) {
  bounds <- as.numeric(bounds)
  query<-.bm_query(bounds,timeout,level$classes)
  selector<-.bm_selector(level$classes)
  key<-.bm_cache_key(bounds,selector)
  path<-file.path(cache_dir,paste0("osm-",key,".rds"))
  if(!refresh) {
    cached<-.bm_cache_find(path,cache_dir,bounds,selector)
    if(!is.null(cached))return(cached$basemap)
  }
  if(offline)stop(errorCondition(
    "No matching basemap cache. Prepare the OpenStreetMap background first with traffic_basemap().",
    class="bdynets_basemap_cache_miss"))
  failures<-character();answer<-NULL
  for(endpoint in endpoints) {
    trial<-tryCatch(.bm_request(query,endpoint,timeout),error=identity)
    if(!inherits(trial,"error")){answer<-trial;break}
    failures<-c(failures,paste(endpoint,conditionMessage(trial)))
  }
  .tm_assert(!is.null(answer),paste("Unable to obtain coordinate-based basemap:",paste(failures,collapse="; ")))
  features<-list()
  for(e in answer$data$elements) {
    if(!identical(e$type,"way"))next
    .tm_assert(!is.null(e$geometry),"Incomplete OSM way geometry; response was not cached")
    .tm_assert(is.list(e$geometry)&&all(vapply(e$geometry,function(p)is.list(p)&&is.numeric(p$lon)&&length(p$lon)==1L&&is.numeric(p$lat)&&length(p$lat)==1L&&all(is.finite(c(p$lon,p$lat))),logical(1))),"Invalid OSM coordinate; incomplete ways are not joined across gaps")
    g<-do.call(rbind,lapply(e$geometry,function(p)c(p$lon,p$lat)))
    .tm_assert(is.matrix(g)&&nrow(g)>=2L&&ncol(g)==2L&&all(is.finite(g)),"Invalid OSM way geometry")
    features[[length(features)+1L]]<-list(type="Feature",geometry=list(type="LineString",coordinates=unname(g)),properties=list(osm_id=as.character(e$id)))
  }
  base<-list(type="FeatureCollection",features=features,attribution="OpenStreetMap contributors (ODbL)",
    provenance=list(provider="OpenStreetMap via Overpass",endpoint=answer$endpoint,query=query,bounds=unname(bounds),
      detail=detail,query_zoom=level$zoom,highway_classes=level$classes,detail_rule=level$rule,reference_view_size=level$view_size,
      retrieved_utc=format(Sys.time(),"%Y-%m-%dT%H:%M:%SZ",tz="UTC"),osm_base=answer$data$osm3s$timestamp_osm_base,
      response_md5=answer$md5,ways=length(features),cache_file=basename(path)))
  .tm_basemap(base)
  .bm_cache_save(list(bounds=bounds,selector=selector,query=query,basemap=base),cache_dir)
  base
}

.bm_scopes <- function(boxes,levels) {
  keep<-vapply(seq_along(boxes),function(i) {
    b<-boxes[[i]]
    covered<-vapply(seq_along(boxes),function(j) {
      a<-boxes[[j]]
      contains<-j!=i&&.bm_covers(a,b)
      strict<-any(a!=b)||j<i
      detail<-is.null(levels[[j]]$classes)||(!is.null(levels[[i]]$classes)&&all(levels[[i]]$classes%in%levels[[j]]$classes))
      contains&&strict&&detail
    },logical(1))
    !any(covered)
  },logical(1))
  which(keep)
}

.bm_merge <- function(parts) {
  features<-unlist(lapply(parts,function(p)p$features),recursive=FALSE)
  if(is.null(features))features<-list()
  if(length(features))features<-features[!duplicated(vapply(features,function(f)f$properties$osm_id,''))]
  .tm_basemap(list(type="FeatureCollection",features=features,attribution="OpenStreetMap contributors (ODbL)",
    provenance=list(provider="OpenStreetMap via Overpass",requests=lapply(parts,function(p)p$provenance))))
}

.bm_overpass <- function(x, boxes, region, cache_dir, offline, refresh, endpoints, timeout,
    detail, road_classes, view_size) {
  .tm_assert(is.character(endpoints) && length(endpoints) > 0L && !anyNA(endpoints) &&
    all(grepl("^https?://", endpoints)), "Supply HTTP(S) Overpass endpoints")
  if (is.null(road_classes)) {
    road_classes <- character()
    if (inherits(x, "trafficmap_data")) {
      roads <- x$roads[.tm_select(x, region)$roads, , drop = FALSE]
      if (nrow(roads)) road_classes <- if ("road_class" %in% names(roads)) as.character(roads$road_class) else NA_character_
    }
  }
  levels <- lapply(boxes, .bm_detail, road_classes = road_classes, detail = detail, view_size = view_size)
  scopes <- .bm_scopes(boxes, levels)
  parts <- unlist(lapply(scopes, function(i) {
    lapply(.bm_query_boxes(boxes[[i]]), .bm_one, level = levels[[i]],
      cache_dir = cache_dir, offline = offline, refresh = refresh,
      endpoints = endpoints, timeout = timeout, detail = detail)
  }), recursive = FALSE)
  .bm_merge(parts)
}

#' Prepare or open an OpenStreetMap background
#'
#' Uses OpenFreeMap vector tiles for roads, water and place names. Tile downloads
#' happen during explicit preparation. Drawing uses local background files.
#'
#' @param x A trafficmap_data or od_aggregation object, coordinate matrix, or table
#'   with longitude/latitude or lon/lat, a prepared OD frame, or an existing
#'   local GeoJSON or basemap RDS file. Local files always work offline.
#' @param bounds Optional west, east, south, north extent or list of extents,
#'   overriding x. Longitude may be continuous across the antimeridian (for
#'   example, 179 to 181).
#' @param region Optional exact traffic region. By default, named regions and
#'   any unassigned roads and events are prepared as separate scopes.
#' @param cache_dir Visible cache directory, relative to the caller by default.
#' @param offline Read a compatible cache without internet access or Python.
#'   An uncovered request raises a `bdynets_basemap_cache_miss` error.
#' @param refresh Fetch tiles again during online preparation.
#' @param timeout Time limit in seconds for the acquisition process.
#' @param python Python 3 executable for online preparation. Install the
#'   `mapbox-vector-tile` Python package before preparing OpenFreeMap caches.
#' @param endpoints,detail,road_classes,view_size Compatibility arguments for
#'   legacy Overpass acquisition. Explicitly supplying any of these selects the
#'   legacy provider. `endpoints` are tried in order. `detail` can be `auto`
#'   for scale-dependent road classes or `all` for all highways. `road_classes`
#'   adds OSM highway classes to the automatic selection, and `view_size` sets
#'   the reference viewport size in CSS pixels.
#'
#' @details OpenFreeMap requests reuse a covering GeoJSON cache at sufficient
#'   tile zoom. Offline lookup can also reuse a verified legacy RDS cache. Use
#'   [traffic_road_extents()] for the viewport of a Flow or Speed map, or
#'   [traffic_map_extent()] with output dimensions for a static OD map.
#' @return A local GeoJSON FeatureCollection suitable for the drawing functions.
#' @export
traffic_basemap <- function(x=NULL,bounds=NULL,region=NULL,
  cache_dir=file.path("data","basemap-cache"),offline=FALSE,refresh=FALSE,
  endpoints=c("https://maps.mail.ru/osm/tools/overpass/api/interpreter","https://overpass-api.de/api/interpreter","https://overpass.private.coffee/api/interpreter"),timeout=900,
  detail="auto",road_classes=NULL,view_size=c(1024,768),python=Sys.which("python3")) {
  .tm_assert(is.logical(offline) && length(offline) == 1L && !is.na(offline) &&
    is.logical(refresh) && length(refresh) == 1L && !is.na(refresh),
    "offline and refresh must be logical flags")
  .tm_assert(!offline || !refresh, "A cache refresh requires online preparation")
  if (is.character(x) && is.null(bounds)) {
    .tm_assert(length(x) == 1L && !is.na(x) && file.exists(x) && !dir.exists(x) && is.null(region) && !refresh,
      "Supply one existing basemap cache file without a region or refresh")
    if (.tm_geojson_path(x)) return(.tm_basemap(x))
    return(.bm_merge(list(.bm_cache_read(x)$basemap)))
  }
  .tm_assert(is.character(cache_dir) && length(cache_dir) == 1L && !is.na(cache_dir) && nzchar(cache_dir),
    "cache_dir must be one visible directory path")
  .tm_assert(is.numeric(timeout) && length(timeout) == 1L && is.finite(timeout) && timeout >= 1,
    "timeout must be positive seconds")
  cache_dir <- path.expand(cache_dir)
  boxes <- if (is.null(bounds)) .bm_bounds(x, region) else if (is.list(bounds)) bounds else list(bounds)
  .tm_assert(length(boxes) > 0L, "Supply at least one map extent")
  boxes <- lapply(boxes, function(box) {
    .tm_validate_extent(box)
    as.numeric(box)
  })

  legacy <- !missing(endpoints) || !missing(detail) || !missing(road_classes) || !missing(view_size)
  if (!legacy && !offline) return(.bm_prepare_openfreemap(boxes, cache_dir, refresh, timeout, python))

  read_overpass <- function(scopes) .bm_overpass(x, scopes, region, cache_dir, offline,
    refresh, endpoints, timeout, detail, road_classes, view_size)
  if (legacy) return(read_overpass(boxes))

  parts <- .bm_read_openfreemap(boxes, cache_dir)
  missing_scopes <- vapply(parts, is.null, logical(1))
  if (all(missing_scopes)) return(read_overpass(boxes))
  if (any(missing_scopes)) {
    parts <- c(parts[!missing_scopes], list(read_overpass(boxes[missing_scopes])))
  }
  .bm_merge_openfreemap(parts)
}

.tm_road_basemap <- function(x, region, viewport, basemap = "auto") {
  options <- is.list(basemap) && is.null(basemap$type) &&
    any(c("mode", "cache_dir", "offline", "refresh") %in% names(basemap))
  if (!options && !(is.character(basemap) && length(basemap) == 1L &&
      basemap %in% c("auto", "cache"))) return(.tm_basemap(basemap))

  spec <- if (options) basemap else list(mode = basemap)
  .tm_require_local_basemap(spec$offline, spec$refresh)
  method <- if (is.null(spec$mode)) "auto" else match.arg(spec$mode, c("auto", "cache"))
  if (method == "auto" && (!isTRUE(getOption("bdynets.basemap.auto", TRUE)) ||
      is.null(viewport) || (!options && !is.null(x$basemap)))) {
    return(.tm_basemap(x$basemap))
  }
  cache_dir <- if (is.null(spec$cache_dir)) file.path("data", "basemap-cache") else spec$cache_dir
  extent <- if (!is.null(viewport)) .tm_context_coverage(.tm_projected_extent(viewport))
  read_cache <- function() traffic_basemap(x, bounds = extent, region = region,
    cache_dir = cache_dir, offline = TRUE)
  if (method == "cache") return(read_cache())
  tryCatch(read_cache(), bdynets_basemap_cache_miss = function(e) NULL)
}
