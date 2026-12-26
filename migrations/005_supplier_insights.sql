-- ChemeNova Supplier Portal — insights, freshness, sustainability fields, document vault
-- Run after 002_supplier_portal.sql in Supabase → SQL Editor. Safe to re-run.
--
-- Adds
--   supplier_listings: CAS number, last_confirmed_at (freshness), PCF / bio-based fields
--                      (named after the PACT / TfS PCF data model), unique ingredient key for CSV upsert
--   get_listing_benchmarks()   competitiveness of the caller's own listings (bands, never competitor prices)
--   supplier_demand_detail()   demand per listing: total, last 90 days, prior 90 days, by application
--   supplier_documents + private storage bucket "supplier-docs" (PDF, max 10 MB) with expiry dates

-- ── Listing fields ──────────────────────────────────────────────────────────
alter table public.supplier_listings
  add column if not exists cas_number          text check (cas_number is null or cas_number ~ '^[0-9]{2,7}-[0-9]{2}-[0-9]$'),
  add column if not exists last_confirmed_at   timestamptz not null default now(),
  add column if not exists pcf_kgco2e_per_kg   numeric(10, 3) check (pcf_kgco2e_per_kg is null or pcf_kgco2e_per_kg >= 0),
  add column if not exists pcf_standard        text check (pcf_standard is null or pcf_standard in
                                                 ('ISO 14067', 'TfS PCF Guideline', 'PACT Methodology', 'GHG Protocol Product', 'Other')),
  add column if not exists pcf_boundary        text not null default 'cradle-to-gate'
                                                 check (pcf_boundary in ('cradle-to-gate', 'cradle-to-grave')),
  add column if not exists pcf_verification    text check (pcf_verification is null or pcf_verification in ('self-declared', 'third-party')),
  add column if not exists pcf_reference_year  integer check (pcf_reference_year is null or pcf_reference_year between 2000 and 2100),
  add column if not exists biobased_carbon_pct numeric(5, 2) check (biobased_carbon_pct is null or biobased_carbon_pct between 0 and 100);

alter table public.supplier_listings
  add column if not exists ingredient_key text generated always as (lower(btrim(ingredient_name))) stored;

create unique index if not exists supplier_listings_supplier_ingredient_uidx
  on public.supplier_listings (supplier_id, ingredient_key);
create index if not exists supplier_listings_key_idx on public.supplier_listings (ingredient_key);

-- Any edit counts as confirming the listing is current.
create or replace function public.supplier_listings_touch()
returns trigger
language plpgsql
set search_path = public
as $$
begin
  new.updated_at := now();
  new.last_confirmed_at := now();
  if tg_op = 'UPDATE' then
    new.created_at := old.created_at;
  end if;
  return new;
end;
$$;

-- ── Competitiveness of my listings ──────────────────────────────────────────
-- Compares each of the caller's listings with other approved suppliers' in-stock or
-- limited listings of the same ingredient. Returns positions and bands only; with
-- fewer than 3 suppliers no ranking is returned, so no competitor price can be inferred.
create or replace function public.get_listing_benchmarks()
returns table (
  listing_id     uuid,
  ingredient     text,
  n_suppliers    integer,
  price_rank     integer,
  price_band     text,   -- lowest | within 5% | 5–15% above | over 15% above
  lead_rank      integer,
  lead_fastest   boolean,
  moq_position   text    -- below median | at median | above median
)
language sql
stable
security definer
set search_path = public
as $$
  with mine as (
    select l.*
      from public.supplier_listings l
      join public.suppliers s on s.id = l.supplier_id
     where s.user_id = auth.uid() and s.status = 'approved'
  ),
  market as (
    select l.id, l.supplier_id, l.ingredient_key, l.price_per_kg, l.lead_time_days, l.moq_kg
      from public.supplier_listings l
      join public.suppliers s on s.id = l.supplier_id
     where s.status = 'approved'
       and l.availability <> 'out_of_stock'
       and l.ingredient_key in (select ingredient_key from mine)
  ),
  stats as (
    select ingredient_key,
           count(distinct supplier_id)::int                          as n,
           min(price_per_kg)                                         as min_price,
           min(lead_time_days)                                       as min_lead,
           percentile_cont(0.5) within group (order by moq_kg)       as med_moq
      from market
     group by ingredient_key
  )
  select m.id,
         m.ingredient_name,
         coalesce(st.n, 0),
         case when st.n >= 3 then
           (select count(*)::int + 1 from market x where x.ingredient_key = m.ingredient_key and x.price_per_kg < m.price_per_kg) end,
         case when st.n >= 3 then
           case when m.price_per_kg <= st.min_price then 'lowest'
                when m.price_per_kg <= st.min_price * 1.05 then 'within 5%'
                when m.price_per_kg <= st.min_price * 1.15 then '5–15% above'
                else 'over 15% above' end end,
         case when st.n >= 3 then
           (select count(*)::int + 1 from market x where x.ingredient_key = m.ingredient_key and x.lead_time_days < m.lead_time_days) end,
         case when st.n >= 3 then m.lead_time_days <= st.min_lead end,
         case when st.n >= 3 then
           case when m.moq_kg < st.med_moq then 'below median'
                when m.moq_kg = st.med_moq then 'at median'
                else 'above median' end end
    from mine m
    left join stats st on st.ingredient_key = m.ingredient_key
   order by m.ingredient_name;
$$;

revoke all on function public.get_listing_benchmarks() from public, anon;
grant execute on function public.get_listing_benchmarks() to authenticated;

-- ── Demand detail for my listings ───────────────────────────────────────────
-- Counts saved formulations only; never returns formulation contents or who made them.
create or replace function public.supplier_demand_detail()
returns table (
  listing_id      uuid,
  ingredient      text,
  total           bigint,
  last_90_days    bigint,
  prior_90_days   bigint,
  by_application  jsonb
)
language sql
stable
security definer
set search_path = public
as $$
  with mine as (
    select l.id, l.ingredient_name, l.ingredient_key
      from public.supplier_listings l
      join public.suppliers s on s.id = l.supplier_id
     where s.user_id = auth.uid() and s.status = 'approved'
  ),
  hits as (
    select m.id as listing_id,
           p.created_at,
           coalesce(nullif(btrim(p.application), ''), 'Other') as application
      from mine m
      join public.intelliform_projects p
        on jsonb_typeof(p.blend) = 'object'
       and exists (select 1 from jsonb_object_keys(p.blend) k where lower(btrim(k)) = m.ingredient_key)
  )
  select m.id,
         m.ingredient_name,
         count(h.listing_id),
         count(h.listing_id) filter (where h.created_at >= now() - interval '90 days'),
         count(h.listing_id) filter (where h.created_at <  now() - interval '90 days'
                                       and h.created_at >= now() - interval '180 days'),
         coalesce((select jsonb_object_agg(a.application, a.n)
                     from (select application, count(*) as n from hits h2
                            where h2.listing_id = m.id group by application
                            order by count(*) desc limit 6) a), '{}'::jsonb)
    from mine m
    left join hits h on h.listing_id = m.id
   group by m.id, m.ingredient_name
   order by 3 desc, m.ingredient_name;
$$;

revoke all on function public.supplier_demand_detail() from public, anon;
grant execute on function public.supplier_demand_detail() to authenticated;

-- ── Document vault ──────────────────────────────────────────────────────────
create table if not exists public.supplier_documents (
  id          uuid primary key default gen_random_uuid(),
  supplier_id uuid not null references public.suppliers(id) on delete cascade,
  listing_id  uuid references public.supplier_listings(id) on delete set null,
  doc_type    text not null check (doc_type in ('SDS', 'TDS', 'CoA', 'Certificate', 'PCF', 'Regulatory', 'Other')),
  title       text not null check (char_length(title) between 1 and 200),
  issued_on   date,
  expires_on  date,
  file_path   text not null,
  created_at  timestamptz not null default now()
);
create index if not exists supplier_documents_supplier_idx on public.supplier_documents (supplier_id);

alter table public.supplier_documents enable row level security;

drop policy if exists "documents owned by approved supplier" on public.supplier_documents;
create policy "documents owned by approved supplier" on public.supplier_documents
  for all to authenticated
  using (supplier_id in (
    select s.id from public.suppliers s
    where s.user_id = (select auth.uid()) and s.status = 'approved'))
  with check (supplier_id in (
    select s.id from public.suppliers s
    where s.user_id = (select auth.uid()) and s.status = 'approved'));

revoke all on public.supplier_documents from anon;
grant select, insert, update, delete on public.supplier_documents to authenticated;
grant all on public.supplier_documents to service_role;

-- Private bucket: PDFs up to 10 MB, one folder per supplier id.
insert into storage.buckets (id, name, public, file_size_limit, allowed_mime_types)
values ('supplier-docs', 'supplier-docs', false, 10485760, array['application/pdf'])
on conflict (id) do update
  set public = false, file_size_limit = 10485760, allowed_mime_types = array['application/pdf'];

drop policy if exists "supplier docs: own folder read" on storage.objects;
create policy "supplier docs: own folder read" on storage.objects
  for select to authenticated
  using (bucket_id = 'supplier-docs' and (storage.foldername(name))[1] in (
    select s.id::text from public.suppliers s
    where s.user_id = (select auth.uid()) and s.status = 'approved'));

drop policy if exists "supplier docs: own folder upload" on storage.objects;
create policy "supplier docs: own folder upload" on storage.objects
  for insert to authenticated
  with check (bucket_id = 'supplier-docs' and (storage.foldername(name))[1] in (
    select s.id::text from public.suppliers s
    where s.user_id = (select auth.uid()) and s.status = 'approved'));

drop policy if exists "supplier docs: own folder delete" on storage.objects;
create policy "supplier docs: own folder delete" on storage.objects
  for delete to authenticated
  using (bucket_id = 'supplier-docs' and (storage.foldername(name))[1] in (
    select s.id::text from public.suppliers s
    where s.user_id = (select auth.uid()) and s.status = 'approved'));
